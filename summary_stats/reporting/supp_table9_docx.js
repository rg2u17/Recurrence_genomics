// Supplementary Table 9, step 2: the Word table. Reads the values written by supp_table9_values.R and writes the docx.
// Needs Node.js and the docx package (npm install, from this folder). Run from summary_stats/reporting/:
//   node supp_table9_docx.js <output.docx> <supp_table9_values.json>
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, ShadingType,
        AlignmentType, PageOrientation, BorderStyle, VerticalAlign } = require('docx');
const FONT = 'Calibri';
const headOcc = ['GWAS source','Method','OR per SD (95% CI)','p','OR top 5% vs Q3 (95% CI)','AUC, null + PRS','ΔAUC vs null (95% CI)','DeLong p'];
const headRec = ['GWAS source','Method','HR per SD (95% CI)','p','HR top 5% vs Q3 (95% CI)','C-index, null + PRS','C-index, null + EAU + PRS','5-year tdAUC, null + EAU + PRS'];
const V = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
const occ = [
 {c:['Reference','Null','–','–','–',V.occ_null,'–','–'], it:true},
 {c:['Cao et al. 2025, published (UKB test half)','PRS-CT (EAS & EUR)','1.35 (1.31–1.39)','–','1.79 (1.60–2.01)','–','–','–'], it:true},
 ...V.occ.map(r => ({c:r.c, b:!!r.b})),
];
const rows = [
 {c:['Reference','Null','–','–','–',V.rec_null_c,'–','–'], it:true},
 {c:['Reference','Null + EAU','EAU high risk '+V.eau_hr,'–','–','–',V.eau_c,V.eau_td], it:true},
 ...V.rec.map(r => ({c:r.c, b:!!r.b})),
 {c:['SPARE (EUR test set) reference','Null / Null + EAU','–','–','–',...V.spare_ref], it:true},
 ...V.spare.map(r => ({c:['SPARE (EUR test set)', ...r]})),
];
// A4 landscape content width: 16838 - 2*1134 = 14570
const widths = [2000,1500,2350,1100,1900,1900,1900,1920];
const total = widths.reduce((a,b)=>a+b,0);
const border = { style: BorderStyle.SINGLE, size: 4, color: '999999' };
const borders = { top: border, bottom: border, left: border, right: border };
const cell = (text, i, opts={}) => new TableCell({
  width: { size: widths[i], type: WidthType.DXA }, borders, verticalAlign: VerticalAlign.CENTER,
  shading: opts.fill ? { fill: opts.fill, type: ShadingType.CLEAR, color: 'auto' } : undefined,
  margins: { top: 50, bottom: 50, left: 80, right: 80 },
  children: [new Paragraph({ alignment: i < 2 ? AlignmentType.LEFT : AlignmentType.CENTER,
    children: [new TextRun({ text, font: FONT, size: 17, bold: !!opts.bold, italics: !!opts.it })] })]
});
const section = (text) => new TableRow({ children: [ new TableCell({ columnSpan: 8, width: { size: total, type: WidthType.DXA }, borders,
  shading: { fill: 'F2F2F2', type: ShadingType.CLEAR, color: 'auto' }, margins: { top: 60, bottom: 60, left: 80, right: 80 },
  children: [ new Paragraph({ children: [ new TextRun({ text, font: FONT, size: 18, bold: true }) ] }) ] }) ] });
// No tableHeader flag: docx writes <w:tblHeader w:val="off"/> for false, which some readers (pandoc)
// still treat as a header row and move to the top of the table.
const hdr = (h) => new TableRow({ children: h.map((x,i)=>cell(x,i,{bold:true, fill:'D9E2F3'})) });
const body = (rs) => rs.map(r => new TableRow({ children: r.c.map((t,i)=>cell(t,i,{bold:r.b, it:r.it})) }));
const table = new Table({
  width: { size: total, type: WidthType.DXA }, columnWidths: widths,
  rows: [ section(`A. Occurrence: test set (${V.occ_n}; ${V.occ_cases} stone formers)`), hdr(headOcc), ...body(occ),
          section(`B. Recurrence: stone formers in the test set (${V.rec_n}; ${V.rec_events} recurrences)`), hdr(headRec), ...body(rows) ]
});
const P = (runs, after=60) => new Paragraph({ spacing: { after }, children: runs.map(r => typeof r === 'string' ? new TextRun({ text: r, font: FONT, size: 18 }) : new TextRun({ font: FONT, size: 18, ...r })) });
const notes = [
 [{text:'Sample. ', bold:true}, `All of Us, trans-ancestry: the 30% test set of a 70/30 training/test split by participant (stratified by genetic ancestry, stone status and recurrence). Occurrence: ${V.occ_n} genotyped participants (${V.occ_cases} stone formers, ${V.occ_controls} without stones). Recurrence: ${V.rec_n} genotyped stone formers with ${V.rec_events} recurrences. Everything chosen from the data (the C+T threshold and the weights combining the ancestry-specific scores) was chosen in the training set. SPARE rows: the 30% held-out European-ancestry test set of the SPARE GWAS (${V.spare_n} stone formers, ${V.spare_events} recurrences; contained within the test set), with its own reference models; SPARE scores were derived from a recurrence GWAS and were not tested for occurrence.`],
 [{text:'Occurrence. ', bold:true}, 'Logistic regression adjusted for current age, sex, principal components 1–10 and genetic ancestry group (null model); odds ratios per SD of the PRS standardised within ancestry. AUC of the null + PRS model from 5-fold cross-validated predictions with DeLong 95% CI; ΔAUC against the null model with the paired DeLong test. Cao et al. 2025 published: their combined EAS & EUR PRS-CT in the UK Biobank white British test half (Fig 4B), shown for comparison.'],
 [{text:'Recurrence. ', bold:true}, 'Prentice–Williams–Peterson gap-time model, stratified by event number, robust SE clustered on participant; adjusted for age at first stone, sex, principal components 1–10, genetic ancestry group and EAU risk group. Per SD = per standard deviation of the PRS standardised within ancestry. Top 5% vs Q3 (both outcomes): participants outside these two groups excluded.'],
 [{text:'Recurrence discrimination. ', bold:true}, 'C-index = Harrell’s C for the PWP model (pairs within event number). tdAUC = inverse-probability-of-censoring-weighted cumulative/dynamic time-dependent AUC at 5 years, any event. Both 5-fold cross-validated within the test set; 95% CI from 200 participant bootstrap replicates.'],
 [{text:'Scores. ', bold:true}, `C+T = clumping and thresholding, threshold chosen in the training set (Updated MA: ${V.ct_newma}; Cao et al. 2025: ${V.ct_cao}, from their three published thresholds). LDpred2-auto and PRS-CSx = population-specific scores (Updated MA: European, East Asian, African and Admixed American; Cao et al. 2025: European and East Asian) combined with weights learned in the training set, for each target ancestry and outcome. Updated MA = fixed-effect, LDSC-corrected meta-analysis excluding All of Us. SPARE = recurrent-event GWAS (saddle point approximation for recurrent events) in the 70% training set. Bold: best-performing score for each outcome (occurrence: ΔAUC; recurrence: C-index of null + EAU + PRS).`],
 [{text:'Abbreviations. ', bold:true}, 'EAU = European Association of Urology core risk stratification; GWAS = genome-wide association study; HR = hazard ratio; OR = odds ratio; AUC = area under the receiver operating characteristic curve; MA = meta-analysis; PRS = polygenic risk score; Q3 = third quintile; tdAUC = time-dependent area under the receiver operating characteristic curve; UKB = UK Biobank.'],
];
const doc = new Document({
  styles: { default: { document: { run: { font: FONT, size: 20 } } } },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE },
                                     margin: { top: 1134, bottom: 1134, left: 1134, right: 1134 } } },
    children: [
      new Paragraph({ spacing: { after: 120 }, children: [ new TextRun({ text: 'Supplementary Table 9', font: FONT, size: 24, bold: true }) ] }),
      table,
      new Paragraph({ spacing: { before: 120, after: 80 }, children: [
        new TextRun({ text: 'Supplementary Table 9. ', font: FONT, size: 18, bold: true }),
        new TextRun({ text: 'Occurrence and recurrence: effect sizes and discrimination of each polygenic risk score in the All of Us test set (trans-ancestry).', font: FONT, size: 18 }) ] }),
      ...notes.map(n => P(n))
    ] }]
});
Packer.toBuffer(doc).then(b => { fs.writeFileSync(process.argv[2], b); console.log('ok'); });
