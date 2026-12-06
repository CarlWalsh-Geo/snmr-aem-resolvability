#!/usr/bin/env bash
# export_figures.sh -- the paper's figures, from the report pages themselves.
#
#   tools/export_figures.sh <page.html> <view> <outstem> [dark|light|both]
#
# PNG: the page is rendered in figure mode at device scale 4. setup() sizes
# every canvas by window.devicePixelRatio, so the canvas backing store IS 4x
# and the capture is the 600 dpi drawing, not an upscaled screen grab --
# 1063 CSS px x 4 = 4252 px across 180 mm.
#
# SVG: the page's own SVG recorder runs over the SAME draw calls and leaves
# the text in the DOM, which is read out here. Headless Chrome will not
# download files dependably, so nothing relies on that.
#
# Writes <outstem>.png, <outstem>.svg and <outstem>.facts.txt -- the caption
# material the figure was built from.
set -u
cd "$(dirname "$0")/.." || exit 1
PAGE="${1:?usage: $0 <page.html> <view> <outstem> [dark|light|both]}"
VIEW="${2:?view: depth | aemfit | misfit}"
STEM="${3:?output stem, without extension}"
THEMES="${4:-both}"; [ "$THEMES" = "both" ] && THEMES="light dark"
[ -f "$PAGE" ] || { echo "no page at $PAGE" >&2; exit 1; }
command -v google-chrome >/dev/null || { echo "google-chrome not found" >&2; exit 1; }
mkdir -p "$(dirname "$STEM")"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
URL="file://$(cd "$(dirname "$PAGE")" && pwd)/$(basename "$PAGE")"
# 1063 CSS px is 180 mm; the page lays its panels out in that width
CSSW=1063
case "$VIEW" in misfit) CSSH=240 ;; aemfit|datafits) CSSH=560 ;; *) CSSH=560 ;; esac
rc=0

for TH in $THEMES; do
  # The plain filename is the LIGHT figure. An unsuffixed file that turned
  # out to be the dark one is how a dark figure reached Neil when he had
  # asked for light.
  SUF="_dark"; [ "$TH" = "light" ] && SUF=""
  # ONE RENDER, BOTH FORMATS, from the page's own export routine. A
  # screenshot of the live page would use the page's layout, which is a
  # different height from the composed figure, so the PNG and the SVG would
  # not be the same picture.
  google-chrome --headless=new --disable-gpu --no-sandbox --hide-scrollbars \
    --window-size=${CSSW},${CSSH} --virtual-time-budget=25000 \
    --enable-logging=stderr --v=0 --dump-dom \
    "${URL}?export=${VIEW}&theme=${TH}&fmt=both" > "$T/dom_$TH.html" 2>"$T/e_$TH" || true
  python3 - "$T/dom_$TH.html" "${STEM}${SUF}" <<'PX'
import sys, re, html, base64
dom = open(sys.argv[1], encoding='utf-8', errors='replace').read()
stem = sys.argv[2]
m = re.search(r'<textarea[^>]*id="svgout"[^>]*>(.*?)</textarea>', dom, re.S)
if m and m.group(1).strip():
    open(stem + '.svg', 'w').write(html.unescape(m.group(1)))
else:
    print("    SVG not found in the DOM")
m = re.search(r'<textarea[^>]*id="pngout"[^>]*>data:image/png;base64,([^<]+)</textarea>', dom, re.S)
if m:
    open(stem + '.png', 'wb').write(base64.b64decode(m.group(1).strip()))
else:
    print("    PNG not found in the DOM")
PX
  if grep -qiE 'Uncaught|TypeError|SyntaxError' "$T/e_$TH"; then
    echo "  JS ERROR ($TH):"; grep -ioE 'Uncaught [^"]*' "$T/e_$TH" | head -2 | sed 's/^/    /'; rc=1
  fi
  # the facts come out of a <title>, so HTML entities have to be undone
  python3 - "$T/dom_$TH.html" "${STEM}.facts.txt" <<'PF'
import sys, re, html
dom = open(sys.argv[1], encoding='utf-8', errors='replace').read()
m = re.search(r'<title>FACTS(.*?)</title>', dom, re.S)
if not m: sys.exit(0)
txt = html.unescape(m.group(1)).strip()
open(sys.argv[2], 'w').write('\n'.join(p.strip() for p in txt.split('|') if p.strip()) + '\n')
PF
done

for f in "${STEM}"*.png "${STEM}"*.svg; do
  [ -s "$f" ] || { echo "  MISSING or EMPTY: $f"; rc=1; continue; }
  printf "  %-52s %s\n" "$f" "$(du -h "$f" | cut -f1)"
done
exit $rc
