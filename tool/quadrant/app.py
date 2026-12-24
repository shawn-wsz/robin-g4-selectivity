"""The interface: paste a SMILES or drop a file, on a laptop, with no server to install.

Python's own `http.server` holds the whole thing, so running the interface needs nothing beyond
what scoring needs — RDKit, NumPy and Matplotlib. It listens on the loopback address only, and
nothing it computes leaves the machine.

    python3 -m quadrant app            # then open http://127.0.0.1:8765

The page shows, for one compound: where it ranks in the screened library, the
applicability-domain verdict, the terms that drove the prediction with their curves, and the
planarity rendering. A dropped file is scored as a batch and comes back as a ranked table.
"""
from __future__ import annotations

import base64
import html
import json
import os
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse

from .branding import EXPANSION, FIT_CELL, NAME, ONE_LINE, VERSION

PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>__NAME__ — __EXPANSION__</title>
<style>
 :root{--ink:#1a1a1a;--meta:#6b6b6b;--rule:#e2e2e2;--up:#b2182b;--down:#2166ac;--bg:#fbfbfa}
 *{box-sizing:border-box}
 body{margin:0;background:var(--bg);color:var(--ink);
  font:16px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
 header{padding:26px 28px 18px;border-bottom:1px solid var(--rule);background:#fff}
 h1{margin:0;font-size:26px;letter-spacing:.02em}
 h1 small{font-weight:400;font-size:16px;color:var(--meta);letter-spacing:0}
 .sub{margin:6px 0 0;color:var(--meta);font-size:14px;max-width:70ch}
 main{padding:22px 28px 60px;max-width:1100px}
 .row{display:flex;gap:10px;flex-wrap:wrap;align-items:flex-start}
 textarea,input[type=text]{flex:1 1 440px;min-height:52px;padding:11px 13px;font:15px/1.4
  ui-monospace,SFMono-Regular,Menlo,monospace;border:1px solid #c9c9c9;border-radius:7px;
  background:#fff;color:var(--ink);resize:vertical}
 button{padding:12px 20px;font-size:15px;border:0;border-radius:7px;background:var(--ink);
  color:#fff;cursor:pointer}
 button.ghost{background:#fff;color:var(--ink);border:1px solid #c9c9c9}
 button:disabled{opacity:.45;cursor:default}
 .examples{margin:12px 0 0;font-size:14px;color:var(--meta)}
 .examples a{color:var(--down);cursor:pointer;text-decoration:none;border-bottom:1px dotted}
 .card{margin:22px 0 0;background:#fff;border:1px solid var(--rule);border-radius:10px;
  padding:20px 22px}
 .headline{font-size:22px;margin:0 0 4px}
 .verdict{font-size:14px;color:var(--meta);margin:0 0 2px}
 .refused{color:var(--up);font-weight:600}
 table{border-collapse:collapse;width:100%;font-size:14px;margin-top:12px}
 th,td{text-align:left;padding:7px 9px;border-bottom:1px solid var(--rule);vertical-align:top}
 th{font-weight:600;color:var(--meta);font-size:12px;text-transform:uppercase;
  letter-spacing:.05em}
 td.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
 .up{color:var(--up)} .down{color:var(--down)}
 img{max-width:100%;height:auto;display:block;margin:14px 0 0}
 .foot{margin:26px 0 0;font-size:13px;color:var(--meta);max-width:78ch}
 .err{color:var(--up)}
 .spin{color:var(--meta);font-size:15px}
 .drop{margin-top:14px;border:1.5px dashed #c9c9c9;border-radius:9px;padding:16px;
  text-align:center;color:var(--meta);font-size:14px;background:#fff}
 .drop.over{border-color:var(--ink);color:var(--ink)}
</style></head><body>
<header>
  <h1>__NAME__ <small>__EXPANSION__</small></h1>
  <p class="sub">__ONE_LINE__. Paste a SMILES, or drop a <code>.smi</code> or
  <code>.csv</code> to rank a whole list. Everything runs on this machine.</p>
</header>
<main>
  <div class="row">
    <textarea id="smi" placeholder="paste a SMILES here"></textarea>
    <button id="go">Score it</button>
  </div>
  <p class="examples">Try:
    <a data-s="COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2">berberine</a> ·
    <a data-s="Cc1cnc(CNC(=O)c2c(=O)c3ccc(N4CCCN(C)CC4)nc3n3c2sc2ccccc23)cn1">CX-5461</a> ·
    <a data-s="O=C1c2c(O)ccc(O)c2C(=O)c2c(NCCNCCO)ccc(NCCNCCO)c21">mitoxantrone</a> ·
    <a data-s="Cc1oc2nc1-c1nc(co1)-c1nc(co1)-c1nc(co1)-c1nc(co1)-c1nc(co1)C1=NC(CS1)c1nc-2c(C)o1">telomestatin (refused)</a>
  </p>
  <div class="drop" id="drop">drop a file of SMILES here to score and rank them</div>
  <div id="out"></div>
  <p class="foot">__FOOT__</p>
</main>
<script>
const out=document.getElementById('out'), smi=document.getElementById('smi');
document.querySelectorAll('.examples a').forEach(a=>a.onclick=()=>{smi.value=a.dataset.s;score();});
document.getElementById('go').onclick=score;
smi.addEventListener('keydown',e=>{if(e.key==='Enter'&&(e.metaKey||e.ctrlKey))score();});
function esc(s){return String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));}
async function score(){
  const v=smi.value.trim(); if(!v)return;
  out.innerHTML='<div class="card spin">scoring, and building a conformer…</div>';
  let r;
  try{ r=await (await fetch('/api/score',{method:'POST',
      headers:{'Content-Type':'application/json'},body:JSON.stringify({smiles:v})})).json(); }
  catch(e){ out.innerHTML='<div class="card err">the interface could not reach the scorer: '
      +esc(e)+'</div>'; return; }
  if(!r.ok){ out.innerHTML='<div class="card"><p class="headline err">Not scored</p><p>'
      +esc(r.error)+'</p></div>'; return; }
  const d=r.data;
  let h='<div class="card"><p class="headline">'+esc(d.headline)+'</p>';
  h+='<p class="verdict'+(d.in_domain===false?' refused':'')+'">'+esc(r.verdict)+'</p>';
  if(d.library_member) h+='<p class="verdict">Already in the screen as '
      +esc(d.library_member)+', so its ROBIN call is evidence rather than a prediction.</p>';
  if(d.in_domain===false) h+='<p class="verdict">The terms below are what the model read. '
    +'They are shown so the refusal can be checked, not as a prediction.</p>';
  h+='<table><thead><tr><th>term</th><th>what it is</th><th class="num">value</th>'
    +'<th class="num">contribution</th></tr></thead><tbody>';
  for(const t of d.top_terms){
    const cls=t.contribution>0?'up':'down';
    h+='<tr><td><b>'+esc(t.readable)+'</b><br><span class="verdict">'+esc(t.term)+'</span></td>'
      +'<td>'+esc(t.meaning)+'</td><td class="num">'+(+t.value).toPrecision(4)+'</td>'
      +'<td class="num '+cls+'">'+(t.contribution>0?'+':'')+t.contribution.toFixed(3)+'</td></tr>';
  }
  h+='</tbody></table>';
  if(r.explanation) h+='<img alt="the terms that drove this prediction, each with its curve" src="data:image/png;base64,'+r.explanation+'">';
  if(r.planarity) h+='<img alt="the compound against its plane of best fit" src="data:image/png;base64,'+r.planarity+'">';
  h+='</div>';
  out.innerHTML=h;
}
const drop=document.getElementById('drop');
drop.ondragover=e=>{e.preventDefault();drop.classList.add('over');};
drop.ondragleave=()=>drop.classList.remove('over');
drop.ondrop=async e=>{
  e.preventDefault(); drop.classList.remove('over');
  const f=e.dataTransfer.files[0]; if(!f)return;
  out.innerHTML='<div class="card spin">scoring '+esc(f.name)+'…</div>';
  const text=await f.text();
  const r=await (await fetch('/api/batch',{method:'POST',
      headers:{'Content-Type':'application/json'},
      body:JSON.stringify({name:f.name,text:text})})).json();
  if(!r.ok){out.innerHTML='<div class="card err">'+esc(r.error)+'</div>';return;}
  let h='<div class="card"><p class="headline">'+esc(r.summary)+'</p>'
    +'<table><thead><tr><th class="num">rank</th><th>name</th><th class="num">percentile</th>'
    +'<th class="num">nearest</th><th>driven by</th></tr></thead><tbody>';
  for(const row of r.rows){
    h+='<tr><td class="num">'+(row.rank??'—')+'</td><td>'+esc(row.name)+'</td>'
      +'<td class="num">'+(row.percentile==null?'—':('top '+(100-row.percentile).toFixed(1)+'%'))
      +'</td><td class="num">'+(row.nearest_tanimoto==null?'—':row.nearest_tanimoto.toFixed(3))
      +'</td><td>'+esc(row.driver||row.headline)+'</td></tr>';
  }
  h+='</tbody></table></div>';
  out.innerHTML=h;
};
</script></body></html>"""


def _page() -> bytes:
    foot = (f"{NAME} {VERSION}. Fitted on {FIT_CELL}. The score is a sum of 224 named term "
            "contributions, which is the fitted model's own log-odds less one constant that is "
            "the same for every compound, so what the tool reports is a rank against the "
            "screened library rather than a probability. A compound below the applicability "
            "floor is refused rather than scored.")
    return (PAGE.replace("__NAME__", html.escape(NAME))
            .replace("__EXPANSION__", html.escape(EXPANSION))
            .replace("__ONE_LINE__", html.escape(ONE_LINE.capitalize()))
            .replace("__FOOT__", html.escape(foot))).encode()


class _Handler(BaseHTTPRequestHandler):
    tool = None
    protocol_version = "HTTP/1.1"

    def log_message(self, fmt, *args):      # quiet; the terminal belongs to the user
        pass

    def _send(self, code: int, body: bytes, ctype: str) -> None:
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, code: int = 200) -> None:
        self._send(code, json.dumps(obj).encode(), "application/json; charset=utf-8")

    def _body(self) -> dict:
        n = int(self.headers.get("Content-Length") or 0)
        if n <= 0 or n > 8 * 1024 * 1024:
            return {}
        try:
            return json.loads(self.rfile.read(n) or b"{}")
        except json.JSONDecodeError:
            return {}

    def do_GET(self):
        if urlparse(self.path).path in ("/", "/index.html"):
            self._send(200, _page(), "text/html; charset=utf-8")
        else:
            self._send(404, b"not found", "text/plain; charset=utf-8")

    def do_POST(self):
        path = urlparse(self.path).path
        if path == "/api/score":
            self._score(self._body())
        elif path == "/api/batch":
            self._batch(self._body())
        else:
            self._json({"ok": False, "error": "no such endpoint"}, 404)

    # ------------------------------------------------------------------ endpoints
    def _score(self, body):
        from . import figures as F
        smiles = (body.get("smiles") or "").strip()
        a = self.tool.assess(smiles, check_membership=True)
        if not a.ok:
            self._json({"ok": False, "error": a.error})
            return
        data = a.as_dict(4)
        payload = {
            "ok": True, "data": data,
            "verdict": a.verdict.sentence if a.verdict else
                       "No library loaded, so no applicability check was made.",
        }
        if a.verdict is None or a.verdict.in_domain:
            payload["explanation"] = base64.b64encode(F.to_png_bytes(
                F.explanation_figure(a.score, self.tool.model, n_terms=4))).decode()
            payload["planarity"] = base64.b64encode(F.to_png_bytes(
                F.planarity_figure(a.score, a.mol_with_hs, self.tool.model))).decode()
        self._json(payload)

    def _batch(self, body):
        text = body.get("text") or ""
        name = body.get("name") or "pasted list"
        rows = _parse_list(text, name)
        if not rows:
            self._json({"ok": False, "error": f"no SMILES found in {name}"})
            return
        if len(rows) > 500:
            rows = rows[:500]
        done, refused, failed = [], 0, 0
        for smi, label in rows:
            a = self.tool.assess(smi)
            d = a.as_dict(2)
            d["name"] = label
            if not a.ok:
                failed += 1
            elif a.verdict is not None and not a.verdict.in_domain:
                refused += 1
            else:
                top = a.score.top(1)
                d["driver"] = (f"{top[0].contribution:+.3f} from "
                               f"{_short(top[0].term)}") if top else ""
            done.append(d)
        ranked = [d for d in done if d.get("ok") and d.get("in_domain", True)]
        ranked.sort(key=lambda d: -d["score"])
        for i, d in enumerate(ranked, 1):
            d["rank"] = i
        done.sort(key=lambda d: (d.get("rank") or 10 ** 9))
        self._json({
            "ok": True,
            "summary": (f"{len(ranked):,} of {len(rows):,} compounds scored and ranked; "
                        f"{refused:,} refused as out of domain, {failed:,} unreadable"),
            "rows": done[:200],
        })


def _short(term: str) -> str:
    from .glossary import short
    return short(term)


def _parse_list(text: str, name: str) -> list[tuple[str, str]]:
    import csv as _csv
    import io as _io
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if name.lower().endswith((".csv", ".tsv")) or ("," in (lines[0] if lines else "")
                                                   and "smiles" in (lines[0].lower()
                                                                    if lines else "")):
        delim = "\t" if name.lower().endswith(".tsv") else ","
        reader = _csv.DictReader(_io.StringIO(text), delimiter=delim)
        cols = {c.lower(): c for c in (reader.fieldnames or [])}
        scol = cols.get("smiles") or cols.get("smile") or cols.get("canonical_smiles")
        ncol = cols.get("name") or cols.get("id") or cols.get("compound")
        if scol:
            return [(r[scol], (r.get(ncol) or f"row{i}") if ncol else f"row{i}")
                    for i, r in enumerate(reader, 1) if r.get(scol)]
    out = []
    for i, ln in enumerate(lines, 1):
        if ln.lstrip().startswith("#"):
            continue
        parts = ln.split()
        out.append((parts[0], parts[1] if len(parts) > 1 else f"line{i}"))
    return out


def serve(host: str = "127.0.0.1", port: int = 8765, floor: float | None = None,
          open_browser: bool = True) -> int:
    from .domain import FLOOR
    from .report import Tool

    print(f"{NAME} {VERSION} — {EXPANSION}")
    print("loading the model and the screened library…", flush=True)
    _Handler.tool = Tool(floor=FLOOR if floor is None else floor)
    if _Handler.tool.library is None:
        print("  no library reference found, so there is no applicability check and no "
              "percentile;\n  run tool/scripts/build_library_reference.py to add them.")
    else:
        print(f"  {len(_Handler.tool.library):,} screened compounds, "
              f"{len(_Handler.tool.model.term_names)} named terms")
    url = f"http://{host}:{port}"
    httpd = ThreadingHTTPServer((host, port), _Handler)
    print(f"\n  open {url}\n  ctrl-C to stop\n", flush=True)
    if open_browser and not os.environ.get("QUADRANT_NO_BROWSER"):
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    finally:
        httpd.server_close()
    return 0
