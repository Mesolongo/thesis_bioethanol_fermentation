#!/bin/bash
# Rebuild docs/assumptions_and_placeholders.pdf from the .md source, with
# horizontal rules between every table row (booktabs longtable + \hline).
# Needed because plain pandoc->PDF doesn't support row-separator lines
# directly for pipe tables; we insert \hline after each \tabularnewline in
# the intermediate .tex.
set -e
cd "$(dirname "$0")/../thesis_bioethanol_fermentation/docs" 2>/dev/null || cd /sessions/cool-zen-cerf/mnt/thesis_bioethanol_fermentation/docs
pandoc assumptions_and_placeholders.md -o /tmp/doc.tex -s -V linkcolor:blue
python3 -c "
import re
with open('/tmp/doc.tex') as f:
    txt = f.read()
txt2 = re.sub(r'\\\\tabularnewline\n(?!\\\\bottomrule)', r'\\\\tabularnewline\n\\\\hline\n', txt)
with open('/tmp/doc.tex','w') as f:
    f.write(txt2)
"
cd /tmp && xelatex -interaction=nonstopmode doc.tex > /tmp/xelatex_build.log 2>&1
xelatex -interaction=nonstopmode doc.tex > /tmp/xelatex_build.log 2>&1
cp /tmp/doc.pdf /sessions/cool-zen-cerf/mnt/thesis_bioethanol_fermentation/docs/assumptions_and_placeholders.pdf
echo "Built. Check /tmp/xelatex_build.log for warnings."
