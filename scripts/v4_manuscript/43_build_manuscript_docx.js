// 43_build_manuscript_docx.js — MANUSCRIPT_v1.md を投稿形式の .docx にする
// 実行: NODE_PATH=$(npm root -g) node 43_build_manuscript_docx.js
const fs = require('fs');
const path = require('path');
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
  ImageRun, PageBreak, Table, TableRow, TableCell, WidthType, ShadingType,
  BorderStyle, LevelFormat, convertInchesToTwip, Footer, PageNumber,
} = require('docx');

const HERE = __dirname;
const MD = fs.readFileSync(path.join(HERE, 'MANUSCRIPT_v1.md'), 'utf8');
const FIGDIR = path.join(HERE, 'figs_paper');
const OUT = path.join(HERE, 'MANUSCRIPT_v1.docx');

const FONT = 'Times New Roman';
const SIZE = 22;            // 11 pt (half-points)
const TABLE_W = 9360;       // 6.5 inch in DXA

// ---------- inline **bold** / *italic* ----------
// ESR 規定：p は小文字の斜体（p = 0.05、p value）。md の正本は変えず docx でだけ斜体にする
const italP = s => s.replace(/(^|[\s(;,\[])p(?=\s?[=<>≤≥]|\s+values?\b)/g, '$1*p*');
function runs(text, opts = {}) {
  text = /\*\*[^*]*\bp\b[^*]*\*\*/.test(text) ? text : italP(text);
  const out = [];
  const re = /(\*\*[^*]+\*\*|\*[^*]+\*)/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), font: FONT, size: SIZE, ...opts }));
    const t = m[0];
    if (t.startsWith('**')) out.push(new TextRun({ text: t.slice(2, -2), bold: true, font: FONT, size: SIZE, ...opts }));
    else out.push(new TextRun({ text: t.slice(1, -1), italics: true, font: FONT, size: SIZE, ...opts }));
    last = m.index + t.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), font: FONT, size: SIZE, ...opts }));
  return out.length ? out : [new TextRun({ text: '', font: FONT, size: SIZE })];
}

const para = (text, opts = {}) => new Paragraph({
  children: runs(text), spacing: { line: 480, after: 120 }, ...opts,
});

function mdTable(lines) {
  const rows = lines.filter(l => !/^\|[\s:|-]+\|$/.test(l))
    .map(l => l.trim().replace(/^\|/, '').replace(/\|$/, '').split('|').map(c => c.trim()));
  if (!rows.length) return null;
  const ncol = Math.max(...rows.map(r => r.length));
  const colW = Math.floor(TABLE_W / ncol);
  return new Table({
    columnWidths: Array(ncol).fill(colW),
    width: { size: TABLE_W, type: WidthType.DXA },
    rows: rows.map((cells, ri) => new TableRow({
      children: Array.from({ length: ncol }, (_, ci) => new TableCell({
        width: { size: colW, type: WidthType.DXA },
        shading: ri === 0 ? { type: ShadingType.CLEAR, fill: 'EDF1F5' } : undefined,
        children: [new Paragraph({
          children: runs(cells[ci] || '', ri === 0 ? { bold: true } : {}),
          spacing: { before: 40, after: 40 },
        })],
      })),
    })),
  });
}

// ---------- markdown -> docx blocks ----------
function convert(md) {
  const out = [];
  const lines = md.split('\n');
  let i = 0;
  while (i < lines.length) {
    const l = lines[i];
    if (/^\s*$/.test(l)) { i++; continue; }
    if (/^---+$/.test(l.trim())) { i++; continue; }

    if (l.startsWith('|')) {                       // table block
      const buf = [];
      while (i < lines.length && lines[i].startsWith('|')) buf.push(lines[i++]);
      const t = mdTable(buf);
      if (t) { out.push(t); out.push(new Paragraph({ text: '', spacing: { after: 160 } })); }
      continue;
    }
    if (l.startsWith('#### ')) { out.push(new Paragraph({ children: runs(l.slice(5)), heading: HeadingLevel.HEADING_4, spacing: { before: 200, after: 100 } })); i++; continue; }
    if (l.startsWith('### ')) { out.push(new Paragraph({ children: runs(l.slice(4)), heading: HeadingLevel.HEADING_3, spacing: { before: 240, after: 100 } })); i++; continue; }
    if (l.startsWith('## ')) { out.push(new Paragraph({ children: runs(l.slice(3)), heading: HeadingLevel.HEADING_2, spacing: { before: 300, after: 140 } })); i++; continue; }
    if (l.startsWith('# ')) { i++; continue; }     // タイトルは表紙で別途出す
    if (/^\*\*(Running title|Authors|Target journal)/.test(l) ||
        /^Division of Breast and Endocrine Surgery/.test(l)) { i++; continue; }
    if (/^[-*] /.test(l)) {                        // bullet
      out.push(new Paragraph({
        children: runs(l.replace(/^[-*] /, '')),
        numbering: { reference: 'bullets', level: 0 },
        spacing: { line: 360, after: 60 },
      }));
      i++; continue;
    }
    out.push(para(l));
    i++;
  }
  return out;
}

// ---------- title page ----------
const titleLine = MD.split('\n').find(l => l.startsWith('# ')).slice(2);
const authors = 'Atsushi Fushimi, Takashi Kazama, Eriko Taguchi, Azusa Fuke, Makiko Kamio, Hiroko Nogi';
const affil = 'Division of Breast and Endocrine Surgery, Department of Surgery, The Jikei University School of Medicine, Tokyo, Japan';

const titleBlocks = [
  new Paragraph({ children: [new TextRun({ text: titleLine, bold: true, font: FONT, size: 32 })],
    alignment: AlignmentType.CENTER, spacing: { before: 1200, after: 400, line: 400 } }),
  new Paragraph({ children: [new TextRun({ text: authors, font: FONT, size: SIZE })],
    alignment: AlignmentType.CENTER, spacing: { after: 160 } }),
  new Paragraph({ children: [new TextRun({ text: affil, font: FONT, size: 20, italics: true })],
    alignment: AlignmentType.CENTER, spacing: { after: 500 } }),
  new Paragraph({ children: [new TextRun({ text: 'Corresponding author: Atsushi Fushimi (fushimi@jikei.ac.jp)   ·   ORCID: 0000-0003-1328-8835', font: FONT, size: 20 })],
    alignment: AlignmentType.CENTER, spacing: { after: 120 } }),
  // 2026-09-28 D13：ESR 規定（Mandatory Files: Do not include a 'Running Title'）により削除
  new Paragraph({ children: [new TextRun({ text: 'Manuscript type: Original research   ·   Word count (main text): approx. 3,000', font: FONT, size: 20 })],
    alignment: AlignmentType.CENTER, spacing: { after: 120 } }),
  new Paragraph({ children: [new PageBreak()] }),
];

// ---------- figures ----------
// 図の説明文は本文の Figure legends 節から取り出す（本文と図で文言がずれないように）
const figLegends = {};
for (let n = 1; n <= 6; n++) {
  const m = MD.match(new RegExp('\\*\\*Figure ' + n + '\\.\\*\\*([^\\n]+)'));
  figLegends['Figure' + n] = 'Figure ' + n + '.' + (m ? m[1] : '');
}
const figBlocks = [new Paragraph({ children: [new PageBreak()] }),
  new Paragraph({ children: runs('**Figures**'), heading: HeadingLevel.HEADING_2, spacing: { after: 200 } })];
for (const name of Object.keys(figLegends)) {
  const p = path.join(FIGDIR, `${name}.png`);
  if (!fs.existsSync(p)) continue;
  const buf = fs.readFileSync(p);
  // 幅6.5inch に収める（元画像のアスペクト比を維持）
  const dims = pngSize(buf);
  const wIn = 6.4, hIn = Math.min(8.4, wIn * dims.h / dims.w);
  figBlocks.push(new Paragraph({
    children: [new ImageRun({ data: buf, type: 'png',
      transformation: { width: Math.round(wIn * 96), height: Math.round(hIn * 96) } })],
    alignment: AlignmentType.CENTER, spacing: { before: 200, after: 100 },
  }));
  figBlocks.push(new Paragraph({ children: runs(figLegends[name]),
    spacing: { after: 300 }, alignment: AlignmentType.LEFT }));
}

function pngSize(buf) {
  return { w: buf.readUInt32BE(16), h: buf.readUInt32BE(20) };
}

// ---------- assemble ----------
// 図の説明文は末尾の図ページ側にだけ置く（本文の Figure legends 節は docx では重複になる）
const MD_BODY = MD.split('\n').slice(1).join('\n')
  .replace(/\n## Figure legends\n[\s\S]*?(?=\n## )/, '\n');
const body = convert(MD_BODY);

function makeDoc(children, withPageNumbers) {
  const props = { page: { size: { width: 12240, height: 15840 }, margin: {
    top: convertInchesToTwip(1), bottom: convertInchesToTwip(1),
    left: convertInchesToTwip(1), right: convertInchesToTwip(1) } } };
  const footers = withPageNumbers ? { default: new Footer({ children: [new Paragraph({
    alignment: AlignmentType.CENTER,
    children: [new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 20 })] })] }) } : undefined;
  return new Document({
    numbering: {
      config: [{
        reference: 'bullets',
        levels: [{ level: 0, format: LevelFormat.BULLET, text: '•', alignment: AlignmentType.LEFT,
          style: { paragraph: { indent: { left: convertInchesToTwip(0.35), hanging: convertInchesToTwip(0.2) } } } }],
      }],
    },
    styles: {
      default: { document: { run: { font: FONT, size: SIZE } } },
      paragraphStyles: [
        { id: 'Heading1', name: 'Heading 1', basedOn: 'Normal', next: 'Normal', quickFormat: true,
          run: { font: FONT, size: 28, bold: true } },
        { id: 'Heading2', name: 'Heading 2', basedOn: 'Normal', next: 'Normal', quickFormat: true,
          run: { font: FONT, size: 26, bold: true } },
        { id: 'Heading3', name: 'Heading 3', basedOn: 'Normal', next: 'Normal', quickFormat: true,
          run: { font: FONT, size: 23, bold: true, italics: true } },
      ],
    },
    sections: [{ properties: props, footers, children }],
  });
}

function write(doc, out) {
  return Packer.toBuffer(doc).then(b => {
    fs.writeFileSync(out, b);
    console.log('wrote', out, (b.length / 1024).toFixed(0) + ' KB');
  });
}

// 通常版（確認用）：表紙＋本文＋図を1ファイルに
write(makeDoc([...titleBlocks, ...body, ...figBlocks], false), OUT);

// 投稿版（MODE=submission）：ESR の Mandatory Files に合わせ、表題ページと本文を分ける。
// 本文はページ番号つき、図は別ファイルで提出するので埋め込まず、Figure legends 節を残す。
if (process.env.MODE === 'submission') {
  const SUBDIR = process.env.SUBDIR || HERE;
  const tp = titleBlocks.slice(0, -1);   // 末尾の改ページを除く
  write(makeDoc(tp, false), path.join(SUBDIR, '01_Title_Page.docx'));
  const mainTitle = new Paragraph({ children: [new TextRun({ text: titleLine, bold: true, font: FONT, size: 28 })],
    alignment: AlignmentType.CENTER, spacing: { after: 300 } });
  const bodyWithLegends = convert(MD.split('\n').slice(1).join('\n'));
  write(makeDoc([mainTitle, ...bodyWithLegends], true), path.join(SUBDIR, '02_Main_Document.docx'));
}
