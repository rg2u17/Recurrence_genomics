# Stream the whole-blood manganese meta-analysis (Moksnes et al. 2024, HUNT+MoBa+PIVUS, CC0;
# DataverseNO doi:10.18710/UYPCL0, META.zip, 16.5 GB) and keep only the SLC30A10 region, without
# saving the zip: the zip is read in place with HTTP range requests (central directory, then the one
# member), decompressed as a stream and filtered line by line. Coordinates are GRCh37.
# Run from this folder: python3 -I 03_fetch_moksnes_manganese.py [peek]
#   -> DIR_SLC/data_public/moksnes2024/Manganese_meta.region_grch37.tsv
import io, os, sys, urllib.request, zipfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config_local import DIR_SLC  # noqa: E402
os.chdir(DIR_SLC)
URL = "https://dataverse.no/api/access/datafile/207184"
MEMBER = "Manganese_meta.hunt_moba_pivus1.tbl"
LO, HI = 220093188 - 500000, 220093188 + 500000          # rs4846607 +/- 500 kb, GRCh37

class HTTPRange(io.RawIOBase):
    def __init__(self, url):
        self.url = urllib.request.urlopen(urllib.request.Request(url, method="GET", headers={"Range": "bytes=0-0"})).geturl()
        r = urllib.request.urlopen(urllib.request.Request(self.url, headers={"Range": "bytes=0-0"}))
        self.size = int(r.headers["Content-Range"].split("/")[1]); self.pos = 0
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos
    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0: return 0
        for a in range(5):
            try:
                r = urllib.request.urlopen(urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"}), timeout=300)
                data = r.read(); break
            except Exception as e:
                err = e
        else: raise err
        b[:len(data)] = data; self.pos += len(data); return len(data)

raw = io.BufferedReader(HTTPRange(URL), buffer_size=16 * 1024 * 1024)
z = zipfile.ZipFile(raw)
names = z.namelist(); m = [n for n in names if n.endswith(MEMBER)]
info = z.getinfo(m[0]); print(m[0], round(info.compress_size / 1e9, 2), "GB compressed,", round(info.file_size / 1e9, 2), "GB raw", file=sys.stderr)
with z.open(m[0]) as fh:
    t = io.TextIOWrapper(fh)
    hdr = t.readline().rstrip("\n"); cols = hdr.split("\t"); print(hdr, file=sys.stderr)
    if len(sys.argv) > 1:
        for _ in range(3): print(t.readline().rstrip(), file=sys.stderr)
        sys.exit(0)
    ci = {c.lower(): i for i, c in enumerate(cols)}
    out = open("data_public/moksnes2024/Manganese_meta.region_grch37.tsv", "w"); out.write(hdr + "\n"); n = k = 0
    for line in t:
        n += 1
        f = line.split("\t")
        chrom, pos = None, None
        if "chr" in ci and "pos" in ci: chrom, pos = f[ci["chr"]], f[ci["pos"]]
        else:
            mk = f[0].split(":")
            if len(mk) >= 2: chrom, pos = mk[0].replace("chr", ""), mk[1].split("_")[0]
        if chrom == "1" and pos and pos.isdigit() and LO <= int(pos) <= HI:
            out.write(line); k += 1
        if n % 2_000_000 == 0: print(n, "lines;", k, "kept", file=sys.stderr)
    out.close(); print(n, "lines read;", k, "kept", file=sys.stderr)
