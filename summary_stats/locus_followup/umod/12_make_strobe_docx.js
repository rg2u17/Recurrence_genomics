// Builds a landscape Word table (STROBE-MR checklist appendix) from a markdown file: a '# ' title line,
// free-text lines, then one pipe table. Requires the npm package docx.
// Usage: NODE_PATH=$(npm root -g) node 12_make_strobe_docx.js <checklist.md> <checklist.docx>
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, ShadingType,
        PageOrientation, HeadingLevel, BorderStyle, VerticalAlign } = require('docx');
const [src, out] = process.argv.slice(2);
const md = fs.readFileSync(src, 'utf8').split('\n');
const title = md.find(l => l.startsWith('# ')).slice(2);
const intro = md.filter(l => l && !l.startsWith('#') && !l.startsWith('|'));
const rows = md.filter(l => l.startsWith('|')).filter(l => !/^\|[-| ]+\|$/.test(l))
  .map(l => l.slice(1, -1).split(' | ').map(c => c.trim().replace(/\\\|/g, '|')));
// **bold** and *italic* -> runs
function runs(text, opts = {}) {
  const out = []; const re = /(\*\*[^*]+\*\*|\*[^*]+\*)/g; let last = 0, m;
  while ((m = re.exec(text))) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), ...opts }));
    const t = m[0];
    out.push(t.startsWith('**') ? new TextRun({ text: t.slice(2, -2), bold: true, ...opts })
                                : new TextRun({ text: t.slice(1, -1), italics: true, ...opts }));
    last = m.index + t.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), ...opts }));
  return out;
}
const W = [1500, 2900, 7158, 2400];              // A4 landscape, 1" margins: 13,958 DXA
const border = { style: BorderStyle.SINGLE, size: 4, color: "999999" };
const borders = { top: border, bottom: border, left: border, right: border };
const cell = (text, i, header) => new TableCell({
  width: { size: W[i], type: WidthType.DXA }, borders,
  shading: header ? { fill: "D9E2EC", type: ShadingType.CLEAR, color: "auto" } : undefined,
  margins: { top: 60, bottom: 60, left: 100, right: 100 }, verticalAlign: VerticalAlign.TOP,
  children: [new Paragraph({ children: runs(text, header ? { bold: true } : {}) })] });
const table = new Table({
  width: { size: 13958, type: WidthType.DXA }, columnWidths: W,
  rows: rows.map((r, k) => new TableRow({ tableHeader: k === 0, cantSplit: true,
                                           children: r.map((c, i) => cell(c, i, k === 0)) })) });
const doc = new Document({
  styles: { default: { document: { run: { font: "Arial", size: 18 } } },
            paragraphStyles: [{ id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
              run: { size: 26, bold: true, font: "Arial" }, paragraph: { spacing: { after: 160 }, outlineLevel: 0 } }] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE },
                                     margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 } } },
    children: [new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(title)] }),
               ...intro.map(l => new Paragraph({ spacing: { after: 120 }, children: runs(l) })),
               table] }] });
Packer.toBuffer(doc).then(b => { fs.writeFileSync(out, b); console.log('wrote', out, rows.length - 1, 'items'); });
