const fs = require('fs'); const path = require('path');
const { Document, Packer, Paragraph, TextRun, ImageRun, Table, TableRow, TableCell, WidthType, ShadingType, BorderStyle, AlignmentType, HeadingLevel, PageOrientation } = require('docx');
const root = path.resolve(__dirname, '..'); const C = JSON.parse(fs.readFileSync(path.join(__dirname, 'content.json'), 'utf8'));
const FONT = 'Times New Roman';
const sizes = { 'Figure1_workflow': [6.9, 4.9], 'Figure2_transcriptome': [6.9, 7.0], 'Figure4_enrichment': null };
const dims = JSON.parse(fs.readFileSync(path.join(__dirname, 'imgdims.json'), 'utf8'));
const run = (t, o = {}) => new TextRun({ text: t, font: FONT, size: 24, ...o });
const para = (t, o = {}) => new Paragraph({ spacing: { after: 140, line: 300 }, alignment: AlignmentType.JUSTIFIED, children: [run(t)], ...o });
const capPara = (t) => { const m = t.match(/^((?:Figure|Table) \d+\.)(.*)$/s); return new Paragraph({ spacing: { before: 60, after: 200, line: 260 }, children: m ? [run(m[1], { bold: true, size: 21 }), run(m[2], { size: 21 })] : [run(t, { size: 21 })] }); };
const img = (name, wIn) => { const [w, h] = dims[name]; const wpx = Math.round(wIn * 96), hpx = Math.round(wpx * h / w);
  return new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 120, after: 60 }, keepNext: true, children: [new ImageRun({ type: 'png', data: fs.readFileSync(path.join(root, 'figures', name + '.png')), transformation: { width: wpx, height: hpx }, altText: { title: name, description: name, name } })] }); };
const border = { style: BorderStyle.SINGLE, size: 4, color: '999999' }; const borders = { top: border, bottom: border, left: border, right: border };
function table(head, rows, widths) {
  const total = widths.reduce((a, b) => a + b, 0);
  const cell = (t, w, hd) => new TableCell({ borders, width: { size: w, type: WidthType.DXA }, shading: hd ? { fill: 'E7E6E6', type: ShadingType.CLEAR } : undefined, margins: { top: 40, bottom: 40, left: 80, right: 80 },
    children: [new Paragraph({ children: [run(t, { size: 18, bold: hd })] })] });
  return new Table({ width: { size: total, type: WidthType.DXA }, columnWidths: widths, rows: [new TableRow({ tableHeader: true, children: head.map((h, i) => cell(h, widths[i], true)) }), ...rows.map(r => new TableRow({ cantSplit: true, children: r.map((t, i) => cell(t, widths[i], false)) }))] });
}
const T1 = [Math.round(9360 * 0.22), Math.round(9360 * 0.43), 9360 - Math.round(9360 * 0.22) - Math.round(9360 * 0.43)];
const tables = {
  t1: [capPara('Table 1. Characteristics of the two RNA-seq datasets and their differential expression analyses.'), table(C.t1h, C.t1, T1)],
  t2: [capPara('Table 2. The 20 hubs with the highest degree (hubs = top 10 % in degree, closeness and betweenness; STRING v12.5, text mining excluded, score ≥ 0.40; all 137 hubs are in Supplementary Table S17). Direction and log2FC (A = GSE151631, B = GSE77938; positive: higher in keratoconus) refer to transcriptomic-layer genes.'), table(C.t2h, C.t2, [470, 830, 1170, 640, 640, 640, 640, 900, 740, 740, 1030, 930])],
  t3: [capPara('Table 3. The eight largest network modules (Louvain, resolution 1.0); all modules are in Supplementary Table S14.'), table(C.t3h, C.t3, [800, 700, 800, 800, 700, 1700, 3860])],
};
const figs = {
  f1: [img('Figure1_workflow', 6.3), capPara(C.cap1)], f2: [img('Figure2_transcriptome', 6.3), capPara(C.cap2)],
  f3: [img('Figure3_network', 6.3), capPara(C.cap3)],
  f4: [img('Figure4_enrichment', 6.3), capPara(C.cap4)],
};
const after = [['We analysed keratoconus', figs.f1], ['Two public bulk RNA-seq datasets', tables.t1], ['The cohorts differ strongly', figs.f2], ['STRING recognised', figs.f3],
  [/^\d+ hubs were identified/, tables.t2], ];
let lastMod = -1; C.blocks.forEach((b, i) => { if (b.t === 'p' && /^Module M\d+ \(/.test(b.text)) lastMod = i; });
const kids = [new Paragraph({ spacing: { after: 240 }, children: [run('Keratoconus genomic–transcriptomic network analysis: Methods and Results', { bold: true, size: 32 })] })];
const isHit = (txt, key) => key instanceof RegExp ? key.test(txt) : txt.startsWith(key);
for (const [bi, b] of C.blocks.entries()) {
  if (b.t === 'h1') kids.push(new Paragraph({ heading: HeadingLevel.HEADING_1, children: [run(b.text, { bold: true, size: 30 })] }));
  else if (b.t === 'h2') kids.push(new Paragraph({ heading: HeadingLevel.HEADING_2, children: [run(b.text, { bold: true, italics: false, size: 26 })] }));
  else if (b.t === 'p') { kids.push(para(b.text)); for (const [k, items] of after) if (isHit(b.text, k)) kids.push(...items); if (bi === lastMod) kids.push(...tables.t3, ...figs.f4); }
}
kids.push(new Paragraph({ heading: HeadingLevel.HEADING_1, children: [run('Supplementary tables (captions)', { bold: true, size: 30 })] }));
kids.push(para('All supplementary tables are provided in one workbook (Supplementary_Tables.xlsx; one sheet per table).'));
for (const [id, t] of C.supp) kids.push(new Paragraph({ spacing: { after: 100, line: 280 }, children: [run(`Supplementary Table ${id}. `, { bold: true, size: 22 }), run(t, { size: 22 })] }));
const doc = new Document({
  styles: { default: { document: { run: { font: FONT, size: 24 } } }, paragraphStyles: [
    { id: 'Heading1', name: 'Heading 1', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: FONT, size: 30, bold: true }, paragraph: { spacing: { before: 360, after: 160 }, keepNext: true, outlineLevel: 0 } },
    { id: 'Heading2', name: 'Heading 2', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: FONT, size: 26, bold: true }, paragraph: { spacing: { before: 240, after: 120 }, keepNext: true, outlineLevel: 1 } }] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1440, bottom: 1440, left: 1273, right: 1273 } } }, children: kids }],
});
Packer.toBuffer(doc).then(buf => { fs.writeFileSync(path.join(root, 'manuscript', 'Methods_and_Results_KeratoconusMultiOmics.docx'), buf); console.log('docx written'); });
