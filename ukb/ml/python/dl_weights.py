"""
dl_weights.py: export a pycox network (DeepSurv / DeepHit) to an .npz of tensors and
score it with numpy alone, so no torch or pycox is needed where the bundle is scored.
Called by R/slim_model_bundles.R as a subprocess and copied into models_slim/ for
07_ml_external_validation.

  python3 dl_weights.py extract  <in.pkl> <out.npz> [kind]
  python3 dl_weights.py score    <in.npz> <features.csv> <out.csv>
  python3 dl_weights.py refscore <in.pkl> <features.csv> <out.csv>   (needs pycox)

Extraction unpickles with pycox/torchtuples classes resolved to stubs, so it needs
torch but not pycox. Each layer is Linear -> ReLU -> BatchNorm -> Dropout (identity at
eval). DeepSurv returns the Cox linear predictor. DeepHit returns interval logits; its
interval-to-time map is not stored by the survivalmodels wrapper, so its score is
ordinal only (valid for discrimination and rank-based thresholds, not absolute risk).
"""
import io, pickle, json
import numpy as np

_STUBBED = ("pycox", "torchtuples", "survivalmodels")


def _unpickle(raw):
    import torch

    class _U(pickle.Unpickler):
        def find_class(self, mod, name):
            if mod.startswith("torchtuples"):          # keep .state_dict()
                return type(name, (torch.nn.Module,), {})
            if mod.startswith(("pycox", "survivalmodels")):
                return type(name, (object,),
                            {"__setstate__": lambda s, d: s.__dict__.update(d)})
            return super().find_class(mod, name)

    return _U(io.BytesIO(raw)).load()


def extract(raw, xnames=None, kind=None):
    """pickle bytes -> (dict of numpy arrays, meta dict)."""
    obj = _unpickle(raw)
    net = getattr(obj, "net", None)
    if net is None or not hasattr(net, "state_dict"):
        raise ValueError("no network with a state_dict found in the pickle")
    w = {k: v.detach().cpu().numpy() for k, v in net.state_dict().items()}
    depth = len({k.split(".")[1] for k in w if k.startswith("net.")})
    out = [v for k, v in w.items() if k.endswith(".weight") and v.ndim == 2][-1]
    meta = {"kind": kind, "n_in": int(next(v for k, v in w.items()
                                           if k.endswith(".weight") and v.ndim == 2).shape[1]),
            "n_out": int(out.shape[0]), "blocks": depth - 1,
            "n_params": int(sum(v.size for v in w.values())),
            "xnames": list(xnames) if xnames is not None else None}
    return w, meta


def save(raw, path_npz, xnames=None, kind=None):
    w, meta = extract(raw, xnames, kind)
    np.savez_compressed(path_npz, **w)
    with open(str(path_npz).replace(".npz", ".json"), "w") as f:
        json.dump(meta, f, indent=1)
    return meta


def load(path_npz):
    with open(str(path_npz).replace(".npz", ".json")) as f:
        meta = json.load(f)
    return dict(np.load(path_npz)), meta


def forward(w, X, eps=1e-5):
    """MLP forward pass in pure numpy. X is (n, n_in), already recipe-transformed."""
    h = np.asarray(X, dtype=np.float64)
    blocks = sorted({int(k.split(".")[1]) for k in w if ".linear." in k})
    for i in blocks:
        h = h @ w[f"net.{i}.linear.weight"].T + w[f"net.{i}.linear.bias"]
        # torchtuples DenseVanillaBlock order: activation(linear(x)) -> batch_norm -> dropout
        h = np.maximum(h, 0.0)               # ReLU
        p = f"net.{i}.batch_norm."
        if p + "running_mean" in w:          # eval-mode batch norm
            h = ((h - w[p + "running_mean"]) / np.sqrt(w[p + "running_var"] + eps)
                 * w[p + "weight"] + w[p + "bias"])
        # dropout is the identity at eval
    last = max(int(k.split(".")[1]) for k in w if k.startswith("net."))
    out = h @ w[f"net.{last}.weight"].T
    if f"net.{last}.bias" in w:
        out = out + w[f"net.{last}.bias"]
    return out.ravel() if out.shape[1] == 1 else out


def cif(w, X):
    """DeepHit cumulative incidence over ordinal intervals (NOT calendar time)."""
    z = forward(w, X)
    z = z - z.max(axis=1, keepdims=True)
    pmf = np.exp(z) / np.exp(z).sum(axis=1, keepdims=True)
    return np.cumsum(pmf, axis=1)


# ---- CLI (run as a subprocess from R) ----
if __name__ == "__main__":
    import sys
    cmd = sys.argv[1]
    if cmd == "extract":
        m = save(open(sys.argv[2], "rb").read(), sys.argv[3],
                 kind=(sys.argv[4] if len(sys.argv) > 4 else None))
        print(json.dumps(m))
    elif cmd == "score":
        w, meta = load(sys.argv[2])
        rows = [l.rstrip("\n").split(",") for l in open(sys.argv[3])]
        hdr, X = rows[0], np.array([[float(v) for v in r] for r in rows[1:]])
        out = forward(w, X)
        if out.ndim == 2:
            # DeepHit: rank on the summed CIF (sum_j CIF_j = J - sum_j S_j, monotone
            # in expected survival); the last-interval CIF is 1 for everyone
            out = cif(w, X).sum(axis=1)
        with open(sys.argv[4], "w") as f:
            f.write("score\n")
            f.writelines("%.17g\n" % float(v) for v in out)
        print(json.dumps({"n": int(len(out)), "n_in": meta["n_in"]}))
    elif cmd == "refscore":
        # reference score from the pycox object, to verify the .npz path; needs pycox
        model = pickle.load(open(sys.argv[2], "rb"))
        rows = [l.rstrip("\n").split(",") for l in open(sys.argv[3])]
        X = np.array([[float(v) for v in r] for r in rows[1:]], dtype="float32")
        out = np.asarray(model.predict(X))
        if out.ndim == 2 and out.shape[1] > 1:
            # same summed-CIF reduction as `score`
            z = out - out.max(1, keepdims=True)
            pmf = np.exp(z) / np.exp(z).sum(1, keepdims=True)
            out = np.cumsum(pmf, 1).sum(axis=1)
        out = out.ravel()
        with open(sys.argv[4], "w") as f:
            f.write("score\n")
            f.writelines("%.17g\n" % float(v) for v in out)
        print(json.dumps({"n": int(len(out))}))
    else:
        raise SystemExit(f"unknown command: {cmd}")
