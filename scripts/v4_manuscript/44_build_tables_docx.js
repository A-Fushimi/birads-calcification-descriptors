// 44_build_tables_docx.js — TABLES_v1.md を .docx にする（横向き・表のみ）
const fs = require('fs'), path = require('path');
const { Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
        Table, TableRow, TableCell, WidthType, ShadingType, PageOrientation,
        convertInchesToTwip } = require('docx');
const HERE = __dirname;
const MD = fs.readFileSync(path.join(HERE, 'TABLES_v1.md'), 'utf8');
const FONT = 'Times New Roman', SIZE = 18, TABLE_W = 13000;

// ESR 規定：p は小文字の斜体（p = 0.05、p value）。md の正本は変えず docx でだけ斜体にする
const italP = s => s.replace(/(^|[\s(;,\[])p(?=\s?[=<>≤≥]|\s+values?\b)/g, '$1*p*');
function runs(text, opts = {}) {
  text = /\*\*[^*]*\bp\b[^*]*\*\*/.test(text) ? text : italP(text);
  const out = []; const re = /(\*\*[^*]+\*\*|\*[^*]+\*)/g; let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), font: FONT, size: SIZE, ...opts }));
    const t = m[0];
    out.push(new TextRun({ text: t.replace(/^\*+|\*+$/g, ''), bold: t.startsWith('**'),
                           italics: !t.startsWith('**'), font: FONT, size: SIZE, ...opts }));
    last = m.index + t.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), font: FONT, size: SIZE, ...opts }));
  return out.length ? out : [new TextRun({ text: '', font: FONT, size: SIZE })];
}
function mdTable(lines) {
  const rows = lines.filter(l => !/^\|[\s:|-]+\|$/.test(l))
    .map(l => l.trim().replace(/^\|/, '').replace(/\|$/, '').split('|').map(c => c.trim()));
  if (!rows.length) return null;
  const ncol = Math.max(...rows.map(r => r.length)), colW = Math.floor(TABLE_W / ncol);
  return new Table({
    columnWidths: Array(ncol).fill(colW), width: { size: TABLE_W, type: WidthType.DXA },
    rows: rows.map((cells, ri) => new TableRow({
      children: Array.from({ length: ncol }, (_, ci) => new TableCell({
        width: { size: colW, type: WidthType.DXA },
        shading: ri === 0 ? { type: ShadingType.CLEAR, fill: 'EDF1F5' } : undefined,
        children: [new Paragraph({ children: runs(cells[ci] || '', ri === 0 ? { bold: true } : {}),
                                   spacing: { before: 20, after: 20 } })],
      })),
    })),
  });
}
const blocks = []; const lines = MD.split('\n'); let i = 0;
while (i < lines.length) {
  const l = lines[i];
  if (/^\s*$/.test(l) || /^---+$/.test(l.trim())) { i++; continue; }
  if (l.startsWith('|')) { const buf = []; while (i < lines.length && lines[i].startsWith('|')) buf.push(lines[i++]);
    const t = mdTable(buf); if (t) { blocks.push(t); blocks.push(new Paragraph({ text: '', spacing: { after: 200 } })); } continue; }
  if (l.startsWith('## ')) { blocks.push(new Paragraph({ children: runs(l.slice(3)), heading: HeadingLevel.HEADING_2, spacing: { before: 320, after: 140 } })); i++; continue; }
  if (l.startsWith('# ')) { blocks.push(new Paragraph({ children: runs(l.slice(2)), heading: HeadingLevel.HEADING_1, spacing: { after: 200 } })); i++; continue; }
  blocks.push(new Paragraph({ children: runs(l), spacing: { after: 120 } })); i++;
}
const doc = new Document({
  styles: { default: { document: { run: { font: FONT, size: SIZE } } } },
  sections: [{ properties: { page: { size: { width: 12240, height: 15840, orientation: PageOrientation.LANDSCAPE },
      margin: { top: convertInchesToTwip(0.8), bottom: convertInchesToTwip(0.8),
                left: convertInchesToTwip(0.8), right: convertInchesToTwip(0.8) } } },
    children: blocks }],
});
Packer.toBuffer(doc).then(b => { fs.writeFileSync(path.join(HERE, 'TABLES_v1.docx'), b);
  console.log('wrote TABLES_v1.docx', (b.length / 1024).toFixed(0) + ' KB'); });
