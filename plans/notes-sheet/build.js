// Build the 6.7810 notes sheet from mini-markdown section files.
// usage: node build.js out.docx fontHalfPts file1.md file2.md ...
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, AlignmentType, LevelFormat, UnderlineType, SectionType } = require('docx');

const [,, out, sizeArg, ...files] = process.argv;
const SZ = parseInt(sizeArg || '18', 10); // half-points
const FONT = 'Arial';

function runs(text, base = {}) {
  const parts = text.split(/(\*\*[^*]+\*\*)/g).filter(s => s.length);
  return parts.map(p => {
    const bold = p.startsWith('**') && p.endsWith('**');
    return new TextRun({ text: bold ? p.slice(2, -2) : p, bold: bold || base.bold, underline: base.underline, font: FONT, size: base.size || SZ });
  });
}

const children = [];
for (const f of files) {
  const lines = fs.readFileSync(f, 'utf8').split(/\r?\n/);
  for (let raw of lines) {
    const line = raw.replace(/\s+$/, '');
    if (!line.trim()) continue;
    if (line.startsWith('## ')) {
      children.push(new Paragraph({
        children: runs(line.slice(3), { bold: true, underline: { type: UnderlineType.SINGLE }, size: SZ + 2 }),
        spacing: { before: 80, after: 20 }, keepNext: true,
      }));
    } else if (line.startsWith('### ')) {
      children.push(new Paragraph({
        children: runs(line.slice(4), { bold: true }),
        spacing: { before: 40, after: 0 }, keepNext: true,
      }));
    } else if (line.startsWith('- ')) {
      children.push(new Paragraph({
        children: runs(line.slice(2)),
        numbering: { reference: 'b', level: 0 },
        spacing: { before: 0, after: 0 },
      }));
    } else {
      children.push(new Paragraph({ children: runs(line), spacing: { before: 0, after: 0 } }));
    }
  }
}

const doc = new Document({
  styles: { default: { document: { run: { font: FONT, size: SZ }, paragraph: { spacing: { line: 228 } } } } },
  numbering: { config: [{ reference: 'b', levels: [{ level: 0, format: LevelFormat.BULLET, text: '•', alignment: AlignmentType.LEFT,
    style: { paragraph: { indent: { left: 180, hanging: 140 } } } }] }] },
  sections: [{
    properties: {
      page: { size: { width: 12240, height: 15840 }, margin: { top: 576, bottom: 576, left: 576, right: 576 } },
      column: { count: 2, space: 360, separate: true },
    },
    children,
  }],
});
Packer.toBuffer(doc).then(b => fs.writeFileSync(out, b));
