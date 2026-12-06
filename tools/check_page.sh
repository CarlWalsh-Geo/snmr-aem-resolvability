#!/usr/bin/env bash
# check_page.sh -- does the page actually run, and is it laid out?
#
#   bash tools/check_page.sh figures/report_3P_uniform.html [...]
#
# WHY THIS EXISTS. A page that builds is not a page that works. On 25 Nov a
# new parameter named T collided with a local tick array also called T, and
# "Uncaught SyntaxError: Identifier 'T' has already been declared" killed the
# whole script: the build succeeded, the file looked right, the slider never
# initialised. Then a layout regression -- .prov's flex:1 1 320px applied in a
# flex COLUMN, giving a 320 px band above the panels -- got past a test that
# only checked behaviour. So this checks both, and neither by eye.
#
#   1. headless console: any Uncaught / ReferenceError / TypeError / SyntaxError
#   2. the script ran: the panel label was populated
#   3. layout: the gap between the header and the panels, and panel heights
#
# The page's script is wrapped in an IIFE, so the probe is injected INSIDE it;
# an injected script outside cannot see any of the page's state, which is the
# right default and the reason this is not a one-liner.
set -u
cd "$(dirname "$0")/.." || exit 1
command -v google-chrome >/dev/null || { echo "google-chrome not found" >&2; exit 2; }
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
fails=0

for PAGE in "$@"; do
  [ -f "$PAGE" ] || { echo "FAIL  $PAGE: no such file"; fails=$((fails+1)); continue; }
  python3 - "$PAGE" "$TMP/probe.html" <<'PY'
import sys
src, dst = sys.argv[1], sys.argv[2]
s = open(src).read()
end = s.rfind('</script>')
close = s.rfind('})()', 0, end)
if close < 0:
    sys.exit("no IIFE close found; cannot inject the probe")
probe = """
try{
  const head=document.querySelector('.head').getBoundingClientRect();
  const pans=document.querySelector('.panels').getBoundingClientRect();
  const o=[];
  // MEASURE FROM THE BANNER WHEN THERE IS ONE. An unverified gate prints a
  // warning block between the header and the panels, which is deliberate and
  // about 100px tall; measured from the header it read as a 102.7px gap and
  // failed a check whose job is to catch accidental whitespace. The banner's
  // presence is itself reported, so it cannot be used to hide a real gap.
  const ban=document.querySelector('.unver');
  const from=ban?ban.getBoundingClientRect().bottom:head.bottom;
  o.push('gap='+(pans.top-from).toFixed(1));
  if(ban) o.push('banner=unverified');
  o.push('n3="'+(document.getElementById('n3').textContent||'')+'"');
  ['c1','c2','c3','c4'].forEach(id=>{const e=document.getElementById(id);
    if(e) o.push(id+'='+e.getBoundingClientRect().height.toFixed(0));});
  document.title='PROBE '+o.join(' ');
}catch(e){ document.title='PROBEFAIL '+e.message; }
"""
open(dst,'w').write(s[:close] + probe + s[close:])
PY
  [ $? -eq 0 ] || { echo "FAIL  $PAGE: could not inject the probe"; fails=$((fails+1)); continue; }

  ERR="$TMP/err.txt"
  TITLE=$(timeout 180 google-chrome --headless=new --disable-gpu --no-sandbox \
    --window-size=1400,900 --enable-logging=stderr --v=0 --virtual-time-budget=6000 \
    --dump-dom "file://$TMP/probe.html" 2>"$ERR" | grep -o '<title>[^<]*</title>' | head -1 |
    sed 's/<[^>]*>//g')
  JS=$(grep -ioE 'Uncaught [^"]*|ReferenceError[^"]*|TypeError[^"]*|SyntaxError[^"]*' "$ERR" | head -2)

  bad=""
  [ -n "$JS" ] && bad="$bad console"
  case "$TITLE" in PROBEFAIL*) bad="$bad probe" ;; PROBE*) ;; *) bad="$bad no-probe" ;; esac
  case "$TITLE" in *'n3=""'*) bad="$bad script-did-not-run" ;; esac
  GAP=$(printf '%s\n' "$TITLE" | grep -oE 'gap=[-0-9.]+' | cut -d= -f2)
  if [ -n "${GAP:-}" ]; then
    awk -v g="$GAP" 'BEGIN{exit !(g+0 > 40 || g+0 < -1)}' && bad="$bad gap=${GAP}px"
  fi

  # EVERY FIGURE MODE IS RENDERED AND MEASURED. Both of the faults in the
  # data-fit tab -- no plot ground, so white lines on a white theme, and a
  # local const F shadowing the page's number formatter, which killed the
  # legend and the whole residual panel -- lived ONLY in a figure-mode path.
  # The console check and the behavioural probe both passed while it was
  # broken. Rendering each mode and counting ink is the check that catches it.
  for FIG in depth aemfit; do
    SHOT="$TMP/${FIG}.png"
    timeout 180 google-chrome --headless=new --disable-gpu --no-sandbox       --window-size=1100,560 --hide-scrollbars --enable-logging=stderr --v=0       --virtual-time-budget=6000 --screenshot="$SHOT"       "file://$(cd "$(dirname "$PAGE")" && pwd)/$(basename "$PAGE")?fig=$FIG"       >/dev/null 2>"$TMP/fig_$FIG.err"
    if grep -qiE 'Uncaught|TypeError|ReferenceError|SyntaxError' "$TMP/fig_$FIG.err"; then
      bad="$bad fig:$FIG:js"
      printf '        %s\n' "$(grep -ioE 'Uncaught [^"]*' "$TMP/fig_$FIG.err" | head -1)"
      continue
    fi
    [ -s "$SHOT" ] || { bad="$bad fig:$FIG:no-png"; continue; }
    INK=$(python3 - "$SHOT" <<'PX'
import sys
from PIL import Image
im = Image.open(sys.argv[1]).convert('RGB')
w, h = im.size
px = im.load()
cols = set()
for y in range(0, h, 3):
    for x in range(0, w, 3):
        cols.add(px[x, y])
print(len(cols))
PX
)
    [ "${INK:-0}" -lt 12 ] && bad="$bad fig:$FIG:flat($INK colours)"
  done

  if [ -z "$bad" ]; then
    echo "ok    $(basename "$PAGE")  ${TITLE#PROBE }"
  else
    echo "FAIL  $(basename "$PAGE") --$bad"
    [ -n "$JS" ] && printf '        %s\n' "$JS"
    printf '        %s\n' "$TITLE"
    fails=$((fails+1))
  fi
done

echo
if [ "$fails" -eq 0 ]; then echo "DONE -- every page runs and is laid out"; exit 0
else echo "$fails page(s) failed"; exit 1; fi
