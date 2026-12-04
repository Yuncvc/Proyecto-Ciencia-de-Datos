# ============================================================
#  Concordancia PRELIMINAR: Magee AE33 (referencia) vs MAAP (alternativo)
#  Black carbon, Estación Portillo — canales crudos (880, 660) y suavizados (880_ONA, 660_ONA)
#
#  Usa el motor 07_motor_concordancia.R y genera:
#    - tablas CSV (resumen y PoA en valores de c de referencia)
#    - un RDS con los resultados completos
#    - un HTML autónomo (Plotly) con, por canal:
#        * tarjetas: n, ρc, IC de ρc (Fisher-z), ρ, C_b, sesgo, límites de acuerdo
#        * Bland–Altman (D = Magee − MAAP vs M) y curva PoA(c) lado a lado
#        * tabla de PoA en tolerancias de referencia (incluye c = sd(Magee))
#
#  Guarda/ejecuta en UTF-8:
#     source("R/08_concordancia.R", encoding = "UTF-8")
# ============================================================

library(tidyverse)
library(jsonlite)
library(here)

source(here("R", "00_config.R"), encoding = "UTF-8")
source(here("R", "07_motor_concordancia.R"), encoding = "UTF-8")

## Parametros --------------------------------------------------
excluir_banderas <- TRUE              # conjunto principal = sin banderas
canales   <- c("880", "660", "880_ONA", "660_ONA")   # crudos + suavizados (ONA)
etiqueta_canal <- c("880"     = "880 nm (crudo)",
                    "660"     = "660 nm (crudo)",
                    "880_ONA" = "880 nm (ONA)",
                    "660_ONA" = "660 nm (ONA)")
c_ref     <- c(0.05, 0.10, 0.20, 0.50)   # tolerancias de referencia (µg/m³); se agrega c = sd(Magee)
n_grid_c  <- 200L                        # puntos de la curva PoA

ruta_res    <- DIR_RES
ruta_tablas <- file.path(ruta_res, "tablas")
ruta_graf   <- file.path(ruta_res, "Graficos Interactivos")
dir.create(ruta_tablas, recursive = TRUE, showWarnings = FALSE)
dir.create(ruta_graf,   recursive = TRUE, showWarnings = FALSE)
ruta_html <- file.path(ruta_graf, "concordancia_preliminar_bc.html")

## Datos -------------------------------------------------------
dat_bc <- readRDS(file.path(ruta_res, "dat_bc.rds"))


## Análisis por canal ------------------------------------------
resultados <- list()
tab_res  <- list()
tab_poa  <- list()
json_can <- list()

for (can in canales) {
  d <- dat_bc %>%
    filter(as.character(canal) == can, is.finite(magee), is.finite(maap)) %>%
    arrange(date)
  if (excluir_banderas) d <- filter(d, is.na(bandera))
  conjunto <- if (excluir_banderas) "sin_banderas" else "todos"

  # --- concordancia principal ---
  D_abs  <- abs(d$magee - d$maap)
  deltas <- seq(0, quantile(D_abs, 0.995, names = FALSE), length.out = n_grid_c)
  res    <- concordancia_par(d$magee, d$maap, deltas = deltas)

  # --- tendencia de D sobre M (sesgo proporcional, descriptivo) ---
  tend <- coef(lm(diff ~ media, data = res$ba_puntos))

  # --- PoA en tolerancias de referencia (+ c = sd de la referencia) ---
  sd_magee <- sd(d$magee)
  c_vals   <- c(c_ref, sd_magee)
  poa_ref  <- tibble(
    etiqueta = c(formatC(c_ref, format = "f", digits = 2), "sd(Magee)"),
    c        = c_vals,
    poa_emp  = map_dbl(c_vals, ~ mean(abs(res$datos$diff) <= .x)),
    poa_norm = map_dbl(c_vals, ~ pnorm((.x - res$ba$bias) / res$ba$sd_diff) -
                                 pnorm((-.x - res$ba$bias) / res$ba$sd_diff))
  )

  resultados[[can]] <- list(res = res, tendencia = tend, poa_ref = poa_ref,
                            sd_magee = sd_magee)

  # --- tablas ---
  tab_res[[can]] <- tibble(
    canal = can, conjunto = conjunto, n = res$n,
    rho_c = res$ccc$rho_c, lower_fisher = res$ccc$lower, upper_fisher = res$ccc$upper,
    rho = res$ccc$rho, C_b = res$ccc$C_b,
    bias = res$ba$bias, sd_diff = res$ba$sd_diff,
    loa_lo = res$ba$loa_lo, loa_hi = res$ba$loa_hi,
    tend_intercepto = unname(tend[1]), tend_pendiente = unname(tend[2]),
    sd_magee = sd_magee
  )
  tab_poa[[can]] <- poa_ref %>% mutate(canal = can, .before = 1)

  message(sprintf("Canal %-8s | n=%d | rho_c=%.4f [%.4f, %.4f] | rho=%.4f | C_b=%.4f | sesgo=%.4f | sd=%.4f",
                  can, res$n, res$ccc$rho_c, res$ccc$lower, res$ccc$upper, res$ccc$rho,
                  res$ccc$C_b, res$ba$bias, res$ba$sd_diff))

  # --- paquete para el HTML ---
  json_can[[can]] <- list(
    display  = unname(etiqueta_canal[[can]]),
    conjunto = conjunto,
    n        = res$n,
    sd_magee = sd_magee,
    ccc   = as.list(res$ccc[1, c("rho_c", "lower", "upper", "rho", "C_b")]),
    ba    = as.list(res$ba[1, c("bias", "sd_diff", "loa_lo", "loa_hi", "z")]),
    tend  = list(a = unname(tend[1]), b = unname(tend[2])),
    M     = I(round(res$ba_puntos$media, 4)),
    D     = I(round(res$ba_puntos$diff, 4)),
    fecha = I(format(d$date, "%Y-%m-%d %H:%M")),
    poa   = list(delta = I(round(res$poa$delta, 5)),
                 emp   = I(round(res$poa$poa_emp, 5)),
                 norm  = I(round(res$poa$poa_norm, 5))),
    poa_ref = poa_ref
  )
}

## Guardar tablas y resultados ---------------------------------
tab_res <- bind_rows(tab_res)
tab_poa <- bind_rows(tab_poa)

readr::write_csv2(tab_res, file.path(ruta_tablas, "05concordancia_preliminar.csv"))
readr::write_csv2(tab_poa, file.path(ruta_tablas, "06poa_c_referencia.csv"))
saveRDS(resultados, file.path(ruta_res, "concordancia_preliminar.rds"))

print(tab_res, width = Inf)
print(tab_poa, n = Inf)

json_datos <- toJSON(json_can, auto_unbox = TRUE, digits = 6, na = "null", dataframe = "rows")
json_orden <- toJSON(canales)


# ============================================================
#  HTML (parte 1: cabecera + estructura)
# ============================================================
html_head <- r"---{<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Concordancia preliminar · Magee AE33 vs MAAP</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<style>
  :root{ --floral:#F7F4EA; --lav:#DED9E2; --peri:#C0B9DD;
    --wist:#80A1D4; --aqua:#75C9C8; --coral:#E4897B; --ink:#2f2a3a; }
  *{box-sizing:border-box;}
  body{margin:0;font-family:system-ui,"Segoe UI",Roboto,sans-serif;
       background:var(--floral);color:var(--ink);}
  header{background:var(--peri);padding:14px 22px;}
  header h1{margin:0;font-size:20px;font-weight:600;}
  header p{margin:4px 0 0;font-size:13px;opacity:.85;}
  .topbar{position:sticky;top:0;z-index:5;}
  .tabs{display:flex;gap:8px;padding:10px 22px 0;background:var(--lav);flex-wrap:wrap;}
  .tab{border:none;background:var(--floral);color:var(--ink);
       padding:8px 18px;border-radius:10px 10px 0 0;font-weight:600;
       font-size:13px;cursor:pointer;opacity:.65;transition:opacity .12s;}
  .tab:hover{opacity:.9;}
  .tab.active{background:#fff;opacity:1;box-shadow:0 -1px 4px rgba(80,70,110,.12);}
  .subbar{height:8px;background:var(--lav);border-bottom:2px solid var(--peri);}
  .wrap{padding:14px 16px;display:flex;flex-direction:column;gap:14px;}
  .cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:10px;}
  .kpi{background:#fff;border-radius:12px;padding:10px 12px;box-shadow:0 1px 5px rgba(80,70,110,.12);}
  .kpi .lab{font-size:11px;opacity:.7;font-weight:600;text-transform:uppercase;letter-spacing:.03em;}
  .kpi .val{font-size:20px;font-weight:600;margin-top:2px;}
  .kpi .sub{font-size:11px;opacity:.75;margin-top:2px;}
  .row2{display:grid;grid-template-columns:1fr 1fr;gap:14px;}
  .card{background:#fff;border-radius:12px;padding:10px 12px;box-shadow:0 1px 5px rgba(80,70,110,.12);}
  .card h2{font-size:14px;margin:2px 0 8px;font-weight:600;}
  .plot{width:100%;height:470px;}
  table{border-collapse:collapse;width:100%;font-size:12px;}
  th,td{padding:5px 8px;text-align:right;border-bottom:1px solid var(--lav);}
  th:first-child,td:first-child{text-align:left;}
  th{background:var(--floral);font-weight:600;}
  tr.hl td{background:rgba(117,201,200,.15);}
  .ctrlrow{display:flex;flex-wrap:wrap;gap:18px;align-items:center;font-size:12px;margin:0 0 6px;min-height:28px;}
  .ctrlrow label{display:flex;align-items:center;gap:6px;cursor:pointer;}
  .ctrlrow input[type=range]{width:200px;accent-color:var(--wist);}
  .ctrlrow input[type=number]{width:86px;padding:3px 6px;border:1px solid var(--peri);border-radius:6px;}
  .nota{padding:4px 22px 22px;font-size:12px;opacity:.8;line-height:1.55;}
  .nota b{opacity:1;}
  @media(max-width:1000px){.row2{grid-template-columns:1fr;}}
</style>
</head>
<body>
<header>
  <h1>Concordancia preliminar · Magee AE33 (referencia) vs MAAP (alternativo)</h1>
  <p>Black carbon, Estación Portillo, bloques de 30 min. Canales crudos y suavizados (ONA). D = Magee − MAAP (D &gt; 0: Magee mide más); M = (Magee + MAAP)/2.</p>
</header>

<div class="topbar">
  <div class="tabs" id="tabs"></div>
  <div class="subbar"></div>
</div>

<div class="wrap">
  <div class="cards" id="cards"></div>

  <div class="row2">
    <div class="card">
      <h2>Bland–Altman</h2>
      <div class="ctrlrow">
        <label><input type="checkbox" id="cbTend" checked>Tendencia lineal D ~ M</label>
        <label><input type="checkbox" id="cbZoom">Zoom al 99% central (M y D)</label>
      </div>
      <div class="plot" id="plot_ba"></div>
    </div>
    <div class="card">
      <h2>Probabilidad de acuerdo vs tolerancia c</h2>
      <div class="ctrlrow">
        <label>c (µg/m³):
          <input type="range" id="cSl" min="0" max="1" step="0.001" value="0.1">
          <input type="number" id="cNum" min="0" max="1" step="0.001" value="0.1">
        </label>
      </div>
      <div class="plot" id="plot_poa"></div>
    </div>
  </div>

  <div class="row2">
    <div class="card">
      <h2>PoA en tolerancias de referencia</h2>
      <div id="tab_poa"></div>
    </div>
  </div>
</div>

<div class="nota">
  <b>CCC de Lin</b>: ρ<sub>c</sub> = ρ·C<sub>b</sub>, con ρ (Pearson) como precisión y
  C<sub>b</sub> como exactitud (cercanía a la recta y = x). El <b>IC</b> es el de Fisher-z
  (epi.ccc), que supone pares independientes; con mediciones cada 30 min la autocorrelación lo
  hace más angosto de lo real, así que debe leerse como preliminar. En <b>Bland–Altman</b>, la
  línea continua es el sesgo medio y las discontinuas los límites de acuerdo sesgo ± 1,96·s. Con el
  <b>zoom al 99% central</b> los ejes se acotan a los cuantiles 0,5% y 99,5% de M y de D (sin
  dejar fuera los límites de acuerdo); el recuadro indica cuántos pares quedan fuera de la vista.
  La <b>probabilidad de acuerdo</b> PoA(c) = P(|D| ≤ c) se muestra en versión <b>empírica</b>
  (proporción observada de |D<sub>i</sub>| ≤ c, sin supuestos) y <b>normal</b>
  (D ~ N(sesgo, s²)); la distancia entre ambas curvas indica
  cuánto se aparta D de la normalidad. La línea gris punteada marca c = sd(Magee), la elección de
  referencia (c proporcional a la desviación estándar del instrumento de
  referencia). 
</div>

<script>
}---"

# ============================================================
#  Datos inyectados desde R
# ============================================================
js_data <- paste0(
  "\nconst DATA  = ", json_datos, ";\n",
  "const ORDER = ", json_orden, ";\n"
)

# ============================================================
#  HTML (parte 2: lógica JS)
# ============================================================
html_tail <- r"---{
// ---------- utilidades ----------
function fmt(v,d){ if(v===null||v===undefined||!isFinite(v)) return '—'; return v.toFixed(d===undefined?3:d); }
function fmtInt(n){ return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, '.'); }
function upperBound(a,x){ let lo=0,hi=a.length; while(lo<hi){const m=(lo+hi)>>1; if(a[m]<=x) lo=m+1; else hi=m;} return lo; }
function quantileT7(sorted,p){
  const n=sorted.length; if(n===0) return NaN;
  if(p<=0) return sorted[0]; if(p>=1) return sorted[n-1];
  const h=(n-1)*p, lo=Math.floor(h);
  return sorted[lo]+(h-lo)*(sorted[Math.min(lo+1,n-1)]-sorted[lo]);
}
function erf(x){ const s=Math.sign(x); x=Math.abs(x); const t=1/(1+0.3275911*x);
  const y=1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-0.284496736)*t+0.254829592)*t*Math.exp(-x*x);
  return s*y; }
function pnorm(z){ return 0.5*(1+erf(z/Math.SQRT2)); }
function cfg(fname){ return { responsive:true, displaylogo:false,
  modeBarButtonsToRemove:['select2d','lasso2d'],
  toImageButtonOptions:{format:'png', filename:fname, scale:2} }; }

// ---------- preparación ----------
ORDER.forEach(k=>{
  const d=DATA[k];
  d._absSorted = d.D.map(Math.abs).sort((a,b)=>a-b);
  d._Ms = d.M.slice().sort((a,b)=>a-b);
  d._Ds = d.D.slice().sort((a,b)=>a-b);
});
let active=ORDER[0];

const tabsDiv=document.getElementById('tabs');
const cbTend=document.getElementById('cbTend'), cbZoom=document.getElementById('cbZoom');
const cSl=document.getElementById('cSl'), cNum=document.getElementById('cNum');

function buildTabs(){
  tabsDiv.innerHTML='';
  ORDER.forEach(k=>{
    const b=document.createElement('button');
    b.className='tab'+(k===active?' active':''); b.type='button'; b.textContent=DATA[k].display;
    b.addEventListener('click',()=>{
      if(k===active) return;
      active=k;
      tabsDiv.querySelectorAll('.tab').forEach(x=>x.classList.remove('active'));
      b.classList.add('active');
      setSlider(); renderAll();
    });
    tabsDiv.appendChild(b);
  });
}

// ---------- tarjetas ----------
function kpi(lab,val,sub){ return '<div class="kpi"><div class="lab">'+lab+'</div><div class="val">'+val+'</div>'
  +(sub?'<div class="sub">'+sub+'</div>':'')+'</div>'; }
function renderCards(){
  const d=DATA[active], c=d.ccc, b=d.ba;
  document.getElementById('cards').innerHTML =
    kpi('n pares', fmtInt(d.n), d.conjunto==='sin_banderas'?'sin banderas':'todos los pares') +
    kpi('ρc (CCC de Lin)', fmt(c.rho_c,4), 'ρc = ρ · C<sub>b</sub>') +
    kpi('IC 95% de ρc', '['+fmt(c.lower,4)+', '+fmt(c.upper,4)+']', 'Fisher-z (supone pares iid)') +
    kpi('ρ (precisión)', fmt(c.rho,4), 'Pearson') +
    kpi('C<sub>b</sub> (exactitud)', fmt(c.C_b,4), 'cercanía a y = x') +
    kpi('Sesgo medio', fmt(b.bias,4)+' <span style="font-size:12px">µg/m³</span>', 's(D) = '+fmt(b.sd_diff,4)) +
    kpi('Límites de acuerdo', '['+fmt(b.loa_lo,3)+', '+fmt(b.loa_hi,3)+']', 'sesgo ± '+fmt(b.z,2)+'·s');
}

// ---------- tablas ----------
function renderTables(){
  const d=DATA[active];
  let p='<table><tr><th>c (µg/m³)</th><th>valor</th><th>PoA empírica</th><th>PoA normal</th></tr>';
  d.poa_ref.forEach(r=>{
    const esSd=(r.etiqueta==='sd(Magee)');
    p+='<tr'+(esSd?' class="hl"':'')+'><td>'+r.etiqueta+'</td><td>'+fmt(r.c,3)+'</td><td>'
      +fmt(r.poa_emp,3)+'</td><td>'+fmt(r.poa_norm,3)+'</td></tr>';
  });
  document.getElementById('tab_poa').innerHTML=p+'</table>';
}


// ---------- Bland–Altman ----------
function hline(y,color,dash,width){ return {type:'line', xref:'paper', x0:0, x1:1, yref:'y', y0:y, y1:y,
  line:{color:color, dash:dash, width:width}}; }
function rlabel(y,text,color){ return {xref:'paper', x:1, xanchor:'right', yref:'y', y:y, yanchor:'bottom',
  text:text, showarrow:false, font:{size:10,color:color}, bgcolor:'rgba(255,255,255,0.7)'}; }
function drawBA(){
  const d=DATA[active], b=d.ba;
  const traces=[{
    type:'scattergl', mode:'markers', x:d.M, y:d.D, customdata:d.fecha, name:'pares',
    marker:{color:'rgba(128,161,212,0.35)', size:3},
    hovertemplate:'%{customdata}<br>M = %{x:.3f}<br>D = %{y:.3f}<extra></extra>', showlegend:false
  }];
  const mMin=d._Ms[0], mMax=d._Ms[d._Ms.length-1];
  if(cbTend.checked){
    traces.push({type:'scatter', mode:'lines', x:[mMin,mMax], y:[d.tend.a+d.tend.b*mMin, d.tend.a+d.tend.b*mMax],
      line:{color:'#8e44ad', width:2}, name:'D ~ M: '+fmt(d.tend.a,3)+' + '+fmt(d.tend.b,3)+'·M', hoverinfo:'skip'});
  }
  const shapes=[ hline(0,'rgba(90,80,110,0.45)','dot',1),
                 hline(b.bias,'#c0392b','solid',2),
                 hline(b.loa_lo,'#c0392b','dash',1.5),
                 hline(b.loa_hi,'#c0392b','dash',1.5) ];
  const ann=[ rlabel(b.bias,'sesgo = '+fmt(b.bias,3),'#c0392b'),
              rlabel(b.loa_hi,'LoA sup = '+fmt(b.loa_hi,3),'#c0392b'),
              rlabel(b.loa_lo,'LoA inf = '+fmt(b.loa_lo,3),'#c0392b') ];
  const xaxis={title:'M = (Magee + MAAP)/2 (µg/m³)', zeroline:false};
  const yaxis={title:'D = Magee − MAAP (µg/m³)', zeroline:false};

  let txt='n = '+fmtInt(d.n);
  const inside=d.D.reduce((c,v)=>c+((v>=b.loa_lo&&v<=b.loa_hi)?1:0),0);
  txt+='<br>dentro de los LoA: '+fmt(100*inside/d.n,1)+'%';

  if(cbZoom.checked){
    const mlo=quantileT7(d._Ms,0.005), mhi=quantileT7(d._Ms,0.995);
    const dlo=Math.min(quantileT7(d._Ds,0.005), b.loa_lo), dhi=Math.max(quantileT7(d._Ds,0.995), b.loa_hi);
    const pm=(mhi-mlo)*0.03, pd=(dhi-dlo)*0.05;
    const x0=mlo-pm, x1=mhi+pm, y0=dlo-pd, y1=dhi+pd;
    xaxis.range=[x0,x1]; yaxis.range=[y0,y1];
    // pares que quedan fuera de la ventana visible (por M, por D o por ambos)
    let outM=0, outD=0, outBoth=0;
    for(let i=0;i<d.n;i++){
      const oM=(d.M[i]<x0||d.M[i]>x1), oD=(d.D[i]<y0||d.D[i]>y1);
      if(oM&&oD) outBoth++; else if(oM) outM++; else if(oD) outD++;
    }
    const nOut=outM+outD+outBoth;
    txt+='<br><b>fuera de la vista: '+fmtInt(nOut)+' ('+fmt(100*nOut/d.n,2)+'%)</b>'
       +'<br>por M '+fmtInt(outM)+' · por D '+fmtInt(outD)+' · por ambos '+fmtInt(outBoth);
  }
  ann.push({xref:'paper', yref:'paper', x:0.01, y:0.99, xanchor:'left', yanchor:'top', showarrow:false, align:'left',
    text:txt, font:{size:10,color:'#555'}, bgcolor:'rgba(255,255,255,0.85)',
    bordercolor:'rgba(80,70,110,0.25)', borderwidth:1, borderpad:3});

  const layout={ title:{text:'Bland–Altman · '+d.display, font:{size:15}},
    xaxis:xaxis, yaxis:yaxis, shapes:shapes, annotations:ann,
    margin:{t:40,r:14,b:48,l:64}, legend:{orientation:'h', y:-0.18, x:0, font:{size:10}},
    showlegend:cbTend.checked, paper_bgcolor:'#fff', plot_bgcolor:'#fff' };
  Plotly.react('plot_ba', traces, layout, cfg('bland_altman_bc_'+active));
}

// ---------- PoA vs c ----------
function setSlider(){
  const d=DATA[active], mx=d.poa.delta[d.poa.delta.length-1];
  const step=Math.max(0.0005, +(mx/400).toPrecision(2));
  [cSl,cNum].forEach(el=>{ el.max=mx.toFixed(4); el.step=step; });
  let v=+cNum.value; if(!(v>=0)||v>mx) v=Math.min(0.1,mx);
  cSl.value=v; cNum.value=v;
}
function drawPoA(){
  const d=DATA[active], b=d.ba, c=+cNum.value;
  const xmax=d.poa.delta[d.poa.delta.length-1];
  const pe=upperBound(d._absSorted,c)/d._absSorted.length;
  const pn=pnorm((c-b.bias)/b.sd_diff)-pnorm((-c-b.bias)/b.sd_diff);
  const traces=[
    {type:'scatter', mode:'lines', x:d.poa.delta, y:d.poa.emp, name:'Empírica', line:{color:'#1f5fbf', width:2.2},
     hovertemplate:'c = %{x:.3f}<br>PoA emp = %{y:.3f}<extra></extra>'},
    {type:'scatter', mode:'lines', x:d.poa.delta, y:d.poa.norm, name:'Modelo normal', line:{color:'#E4897B', width:2, dash:'dash'},
     hovertemplate:'c = %{x:.3f}<br>PoA normal = %{y:.3f}<extra></extra>'},
    {type:'scatter', mode:'markers', x:[c,c], y:[pe,pn], marker:{color:['#1f5fbf','#E4897B'], size:9, line:{color:'#fff',width:1}},
     hoverinfo:'skip', showlegend:false}
  ];
  const shapes=[{type:'line', xref:'x', x0:c, x1:c, yref:'paper', y0:0, y1:1,
                 line:{color:'rgba(90,80,110,0.55)', dash:'dot', width:1.2}}];
  const ann=[{xref:'paper', yref:'paper', x:0.98, y:0.04, xanchor:'right', yanchor:'bottom', showarrow:false, align:'right',
      text:'c = '+fmt(c,3)+' µg/m³<br>PoA empírica = '+fmt(pe,3)+'<br>PoA normal = '+fmt(pn,3),
      font:{size:11,color:'#444'}, bgcolor:'rgba(255,255,255,0.85)', bordercolor:'rgba(80,70,110,0.25)', borderwidth:1, borderpad:4}];
  // referencia c = sd(Magee), si cae dentro del rango graficado
  if(d.sd_magee<=xmax){
    shapes.push({type:'line', xref:'x', x0:d.sd_magee, x1:d.sd_magee, yref:'paper', y0:0, y1:1,
                 line:{color:'rgba(120,120,120,0.8)', dash:'dashdot', width:1.2}});
    ann.push({xref:'x', x:d.sd_magee, yref:'paper', y:1, xanchor:'left', yanchor:'top', showarrow:false,
              text:' sd(Magee) = '+fmt(d.sd_magee,3), font:{size:10,color:'#666'}});
  }
  const layout={ title:{text:'PoA(c) = P(|D| ≤ c) · '+d.display, font:{size:15}},
    xaxis:{title:'c (µg/m³)', zeroline:false, range:[0, xmax]},
    yaxis:{title:'Probabilidad de acuerdo', range:[0,1.02]},
    shapes:shapes, annotations:ann,
    margin:{t:40,r:14,b:48,l:58}, legend:{orientation:'h', y:-0.18, x:0, font:{size:10}},
    paper_bgcolor:'#fff', plot_bgcolor:'#fff' };
  Plotly.react('plot_poa', traces, layout, cfg('poa_bc_'+active));
}

function renderAll(){ renderCards(); renderTables(); drawBA(); drawPoA(); }

// ---------- controles ----------
cbTend.addEventListener('change',drawBA);
cbZoom.addEventListener('change',drawBA);
cSl.addEventListener('input',()=>{ cNum.value=cSl.value; drawPoA(); });
cNum.addEventListener('input',()=>{ let v=+cNum.value; if(isNaN(v)) return;
  v=Math.max(0,Math.min(+cSl.max,v)); cSl.value=v; drawPoA(); });

// ---------- init ----------
buildTabs(); setSlider(); renderAll();
window.addEventListener('resize',()=>{ Plotly.Plots.resize('plot_ba'); Plotly.Plots.resize('plot_poa'); });
</script>
</body>
</html>
}---"

# ============================================================
#  Escribir (UTF-8 binario)
# ============================================================
html <- paste0(html_head, js_data, html_tail)
con <- file(ruta_html, open = "wb")
writeBin(charToRaw(enc2utf8(html)), con)
close(con)
message("\nHTML generado en:\n  ", ruta_html)
