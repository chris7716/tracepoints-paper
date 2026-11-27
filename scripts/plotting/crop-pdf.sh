#!/usr/bin/env bash
# Crop figures to their content, in place.
# PDF: Ghostscript bbox (ignores the white background), then a new page of that size.
# PNG: Pillow, trims near-white borders.
# Usage: bash scripts/plotting/crop-pdf.sh <file.pdf|file.png> ...   (margin: CROP_MARGIN pt, default 1)
set -euo pipefail
m=${CROP_MARGIN:-1}
for f in "$@"; do
  [ -s "$f" ] || { echo "crop-pdf: missing or empty $f" >&2; exit 1; }
  case "$f" in
    *.png)
      python3 - "$f" <<'EOF'
import sys
from PIL import Image, ImageChops
f = sys.argv[1]; im = Image.open(f); rgb = im.convert('RGB')
box = ImageChops.difference(rgb, Image.new('RGB', rgb.size, 'white')).point(lambda v: 255 if v > 8 else 0).getbbox()
if not box: sys.exit(f'crop-pdf: {f} is blank')
im.crop(box).save(f); print(f'crop-pdf: {f} {rgb.size[0]}x{rgb.size[1]} px -> {box[2]-box[0]}x{box[3]-box[1]} px')
EOF
      ;;
    *.pdf)
      bb=$(gs -q -dBATCH -dNOPAUSE -sDEVICE=bbox "$f" 2>&1 | awk '/%%HiResBoundingBox/ {print $2, $3, $4, $5}')
      [ -n "$bb" ] || { echo "crop-pdf: no bounding box for $f" >&2; exit 1; }
      read -r x0 y0 x1 y1 <<< "$bb"
      read -r w h dx dy <<< "$(awk -v a="$x0" -v b="$y0" -v c="$x1" -v d="$y1" -v m="$m" \
        'BEGIN { printf "%.0f %.0f %.3f %.3f", c - a + 2 * m + 0.5, d - b + 2 * m + 0.5, m - a, m - b }')"
      old=$(pdfinfo "$f" | awk '/Page size/ {print $3 "x" $5}')
      tmp=$(mktemp --suffix=.pdf)
      gs -q -dBATCH -dNOPAUSE -sDEVICE=pdfwrite -o "$tmp" -dDEVICEWIDTHPOINTS="$w" -dDEVICEHEIGHTPOINTS="$h" -dFIXEDMEDIA \
        -c "<</PageOffset [$dx $dy]>> setpagedevice" -f "$f"
      [ -s "$tmp" ] || { echo "crop-pdf: gs wrote nothing for $f" >&2; exit 1; }
      mv "$tmp" "$f"
      echo "crop-pdf: $f ${old} pt -> ${w}x${h} pt"
      ;;
    *) echo "crop-pdf: unsupported file $f" >&2; exit 1 ;;
  esac
done
