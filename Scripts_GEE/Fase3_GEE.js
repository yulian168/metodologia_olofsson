/*******************************************************************************
 *  APP – ANÁLISIS, FASE 3: ÁREAS ESTIMADAS Y EXACTITUD (Olofsson et al., 2014)
 *  Google Earth Engine (Code Editor y GEE Apps)
 *
 *  Equivale a la herramienta «Fase 3 – Estimación de áreas y exactitud» de
 *  ArcGIS Pro. Todo se configura desde el panel; no hace falta editar el código.
 *
 *  Entrada: la tabla interpretada que exporta la aplicación de la Fase 2
 *  (asset, o el CSV descargado y subido como asset de tabla). Necesita, para
 *  cada punto, la clase del mapa, la clase de referencia (CLASE_REF) y el área
 *  del estrato en el mapa (la calcula la Fase 1). Los campos se detectan solos.
 *
 *  Calcula (Olofsson et al. 2014, ecuaciones 2 a 11):
 *    - matriz de error en conteos y en proporciones de área (p_ij)
 *    - área estimada de cada clase con su error estándar e intervalo
 *    - exactitud global, de usuario y de productor con sus intervalos
 ******************************************************************************/


// =============================================================================
// 1. MOTOR DE CÁLCULO (JavaScript del lado del cliente)
// =============================================================================
// <<OLOFSSON_INICIO>>
var Z = {0.90: 1.6449, 0.95: 1.96, 0.99: 2.5758};

function analisisOlofsson(areaMapa, pares, z) {
  // areaMapa: {codigo_estrato: área en ha}; pares: [[clase_mapa, clase_ref], ...]
  var estratos = Object.keys(areaMapa).map(Number).sort(function(a, b) { return a - b; });
  var claseSet = {};
  estratos.forEach(function(c) { claseSet[c] = true; });
  pares.forEach(function(p) { claseSet[p[1]] = true; });
  var clases = Object.keys(claseSet).map(Number).sort(function(a, b) { return a - b; });

  var A = 0;
  estratos.forEach(function(i) { A += areaMapa[i]; });
  var W = {}, n = {}, ni = {}, avisos = [];
  estratos.forEach(function(i) {
    W[i] = areaMapa[i] / A;
    ni[i] = 0;
    n[i] = {};
    clases.forEach(function(j) { n[i][j] = 0; });
  });
  pares.forEach(function(p) {
    if (n[p[0]] === undefined) {
      throw new Error('El punto con clase de mapa ' + p[0] + ' no corresponde a ningún estrato con área.');
    }
    n[p[0]][p[1]] += 1;
    ni[p[0]] += 1;
  });
  estratos.forEach(function(i) {
    if (ni[i] === 0) throw new Error('El estrato ' + i + ' no tiene puntos: no se puede estimar.');
    if (ni[i] < 2) avisos.push('El estrato ' + i + ' tiene menos de 2 puntos: su varianza no se puede calcular.');
  });

  // Proporciones de área p_ij = W_i n_ij / n_i.
  var p = {}, pcol = {};
  clases.forEach(function(j) { pcol[j] = 0; });
  estratos.forEach(function(i) {
    p[i] = {};
    clases.forEach(function(j) {
      p[i][j] = W[i] * n[i][j] / ni[i];
      pcol[j] += p[i][j];
    });
  });

  // Áreas estimadas y su error estándar (ecuaciones 9 a 11)
  var areaEst = {}, seArea = {}, icArea = {};
  clases.forEach(function(j) {
    var v = 0;
    estratos.forEach(function(i) {
      if (ni[i] > 1) {
        var f = n[i][j] / ni[i];
        v += W[i] * W[i] * f * (1 - f) / (ni[i] - 1);
      }
    });
    areaEst[j] = A * pcol[j];
    seArea[j] = A * Math.sqrt(v);
    icArea[j] = z * seArea[j];
  });

  // Exactitud global, de usuario y de productor (ecuaciones 2 a 8)
  var OA = 0, vOA = 0, UA = {}, seUA = {}, PA = {}, sePA = {};
  estratos.forEach(function(i) {
    var u = (n[i][i] || 0) / ni[i];
    UA[i] = u;
    seUA[i] = ni[i] > 1 ? Math.sqrt(u * (1 - u) / (ni[i] - 1)) : NaN;
    OA += p[i][i] || 0;
    if (ni[i] > 1) vOA += W[i] * W[i] * u * (1 - u) / (ni[i] - 1);
  });
  clases.forEach(function(j) {
    if (areaMapa[j] === undefined) { PA[j] = NaN; sePA[j] = NaN; return; }
    if (pcol[j] === 0) { PA[j] = NaN; sePA[j] = NaN; return; }
    var P = p[j][j] / pcol[j];
    var Nj = A * pcol[j];                          // área estimada de la clase j
    var t1 = Math.pow(areaMapa[j], 2) * Math.pow(1 - P, 2) *
             UA[j] * (1 - UA[j]) / (ni[j] - 1);
    var t2 = 0;
    estratos.forEach(function(i) {
      if (i === j || ni[i] < 2) return;
      var f = n[i][j] / ni[i];
      t2 += Math.pow(areaMapa[i], 2) * f * (1 - f) / (ni[i] - 1);
    });
    PA[j] = P;
    sePA[j] = Math.sqrt((t1 + P * P * t2) / (Nj * Nj));
  });

  return {estratos: estratos, clases: clases, A: A, W: W, n: n, ni: ni, p: p,
          pcol: pcol, areaEst: areaEst, seArea: seArea, icArea: icArea,
          OA: OA, seOA: Math.sqrt(vOA), UA: UA, seUA: seUA, PA: PA, sePA: sePA,
          z: z, avisos: avisos};
}
// <<OLOFSSON_FIN>>

var CAMPOS_MAPA = ['Estrato_ID', 'CLASE_MAPA'];
var CAMPOS_REF = ['CLASE_REF'];
var CAMPOS_AREA = ['Area_estrato_ha', 'AREA_HA'];
var CAMPOS_NOMBRE = ['NOMBRE', 'Clase_Indicador', 'NOMBRE_MAPA'];
var CAMPOS_ID = ['ID_CIEGO', 'Punto_ID', 'ID', 'ID_PUNTO'];
var SIN_CAMPO = '(ninguno)';

function primerCampo(props, candidatos) {
  for (var k = 0; k < candidatos.length; k++) { if (candidatos[k] in props) return candidatos[k]; }
  return null;
}
function f2(x, d) { return (x === undefined || isNaN(x)) ? '—' : x.toFixed(d); }
function vacio(v) { return v === undefined || v === null || v === ''; }


// =============================================================================
// 2. INTERFAZ
// =============================================================================
var sTitulo = {fontSize: '20px', fontWeight: 'bold', margin: '8px 8px 0 8px'};
var sSeccion = {fontSize: '14px', fontWeight: 'bold', margin: '14px 8px 4px 8px', color: '1a5e1a'};
var sNota = {fontSize: '11px', color: '666666', margin: '0 8px 4px 8px'};
var sError = {fontSize: '12px', color: 'b00020', margin: '4px 8px', whiteSpace: 'pre-wrap'};
var sOk = {fontSize: '13px', color: '1a5e1a', margin: '4px 8px', fontWeight: 'bold'};

function fila(widgets) { return ui.Panel(widgets, ui.Panel.Layout.flow('horizontal')); }
function etiqueta(t, ancho) { return ui.Label(t, {width: ancho || '130px'}); }
function mostrarPanel(p, si) { p.style().set('shown', si); }

var panel = ui.Panel({style: {width: '430px', padding: '4px'}});
var pnlRes = ui.Panel({style: {stretch: 'both', padding: '8px'}});
ui.root.clear();
ui.root.setLayout(ui.Panel.Layout.flow('horizontal'));
ui.root.add(panel);
ui.root.add(pnlRes);
pnlRes.add(ui.Label('Los resultados aparecerán aquí.', sNota));

panel.add(ui.Label('Áreas y exactitud – Olofsson (Fase 3)', sTitulo));
panel.add(ui.Label('Estimación de áreas y evaluación de exactitud a partir de los puntos ' +
                   'interpretados (Olofsson et al., 2014).', sNota));

// 1. Tabla
panel.add(ui.Label('1. Tabla interpretada de la Fase 2 (asset)', sSeccion));
var txtAsset = ui.Textbox({placeholder: 'projects/mi-proyecto/assets/Fase2_avance_...',
                           style: {width: '400px'}});
var btnCargar = ui.Button({label: 'Cargar tabla', style: {stretch: 'horizontal'}});
var lblCarga = ui.Label('', sNota);
panel.add(txtAsset).add(btnCargar).add(lblCarga);

var pnlOpc = ui.Panel([], null, {shown: false});
panel.add(pnlOpc);

// 2. Campos
pnlOpc.add(ui.Label('2. Campos', sSeccion));
var selMapa = ui.Select({items: [SIN_CAMPO], style: {width: '220px'}});
var selRef = ui.Select({items: [SIN_CAMPO], style: {width: '220px'}});
var selArea = ui.Select({items: [SIN_CAMPO], style: {width: '220px'}});
pnlOpc.add(fila([etiqueta('Clase del mapa:'), selMapa]));
pnlOpc.add(fila([etiqueta('Clase de referencia:'), selRef]));
pnlOpc.add(fila([etiqueta('Área del estrato (ha):'), selArea]));

// 3. Clases
pnlOpc.add(ui.Label('3. Clases', sSeccion));
pnlOpc.add(ui.Label('Revise los nombres. El área de cada estrato del mapa se lee de la tabla; ' +
                    'si no está, escríbala en hectáreas. Las clases que solo aparecen en la ' +
                    'referencia no llevan área.', sNota));
var pnlClases = ui.Panel();
pnlOpc.add(pnlClases);

// 4. Opciones
pnlOpc.add(ui.Label('4. Opciones', sSeccion));
var selNivel = ui.Select({items: [{label: '90 %', value: '0.90'}, {label: '95 %', value: '0.95'},
                                  {label: '99 %', value: '0.99'}], value: '0.95', style: {width: '100px'}});
var selFaltan = ui.Select({items: [{label: 'Detener y listarlos', value: 'detener'},
                                   {label: 'Excluirlos con advertencia', value: 'excluir'}],
                           value: 'detener', style: {width: '220px'}});
pnlOpc.add(fila([etiqueta('Nivel de confianza:'), selNivel]));
pnlOpc.add(fila([etiqueta('Puntos sin interpretar:'), selFaltan]));
var selVacios = ui.Select({items: [{label: 'Detener y explicar', value: 'detener'},
                                   {label: 'Calcular sin esos estratos', value: 'omitir'}],
                           value: 'detener', style: {width: '220px'}});
pnlOpc.add(fila([etiqueta('Estratos sin puntos interpretados:'), selVacios]));
pnlOpc.add(ui.Label('"Calcular sin esos estratos" saca del análisis el estrato vacío y su área: ' +
                    'los resultados son válidos solo para el resto del mapa.', sNota));
var btnCalcular = ui.Button({label: '▶ Calcular áreas y exactitud',
                             style: {stretch: 'horizontal', fontWeight: 'bold'}});
var lblErr = ui.Label('', sError);
pnlOpc.add(btnCalcular).add(lblErr);


// =============================================================================
// 3. LÓGICA
// =============================================================================
var feats = [];        // propiedades de cada punto
var filasClase = {};   // código -> {nombre: Textbox, area: Textbox|null}
var nombresIni = {};   // código -> nombre sugerido

function leerClases() {
  var cm = selMapa.getValue(), cr = selRef.getValue(), ca = selArea.getValue();
  var mapa = {}, ref = {}, areas = {}, inconsistentes = {};
  feats.forEach(function (pr) {
    var m = Number(pr[cm]);
    if (!vacio(pr[cm]) && !isNaN(m)) {
      mapa[m] = true;
      if (ca !== SIN_CAMPO && !vacio(pr[ca])) {
        var a = Number(pr[ca]);
        if (areas[m] !== undefined && Math.abs(areas[m] - a) > 1e-6 * Math.max(a, 1)) inconsistentes[m] = true;
        areas[m] = a;
      }
    }
    var r = Number(pr[cr]);
    if (!vacio(pr[cr]) && !isNaN(r) && r !== -99 && r !== -1) ref[r] = true;
  });
  return {mapa: mapa, ref: ref, areas: areas, inconsistentes: inconsistentes};
}

function construirClases() {
  var c = leerClases();
  var anteriores = {};
  Object.keys(filasClase).forEach(function (k) {
    anteriores[k] = {nombre: filasClase[k].nombre.getValue(),
                     area: filasClase[k].area ? filasClase[k].area.getValue() : null};
  });
  pnlClases.clear();
  filasClase = {};
  var codigos = {};
  Object.keys(c.mapa).forEach(function (k) { codigos[k] = true; });
  Object.keys(c.ref).forEach(function (k) { codigos[k] = true; });
  var lista = Object.keys(codigos).sort(function (a, b) { return Number(a) - Number(b); });
  if (!lista.length) { pnlClases.add(ui.Label('No hay clases con esos campos.', sError)); return; }
  pnlClases.add(fila([ui.Label('Código', {width: '50px', fontWeight: 'bold'}),
                      ui.Label('Nombre', {width: '180px', fontWeight: 'bold'}),
                      ui.Label('Área en el mapa (ha)', {fontWeight: 'bold'})]));
  lista.forEach(function (k) {
    var ant = anteriores[k] || {};
    var txtN = ui.Textbox({value: ant.nombre || nombresIni[k] || ('Clase ' + k), style: {width: '170px'}});
    var widgets = [ui.Label(k, {width: '50px'}), txtN];
    var txtA = null;
    if (c.mapa[k]) {
      var valor = !vacio(ant.area) ? ant.area : (c.areas[k] !== undefined ? String(c.areas[k]) : '');
      txtA = ui.Textbox({value: valor, placeholder: 'ha', style: {width: '120px'}});
      widgets.push(txtA);
    } else {
      widgets.push(ui.Label('solo en la referencia', sNota));
    }
    filasClase[k] = {nombre: txtN, area: txtA};
    pnlClases.add(fila(widgets));
  });
  Object.keys(c.inconsistentes).forEach(function (k) {
    pnlClases.add(ui.Label('Aviso: el estrato ' + k + ' tiene áreas distintas en la tabla; se usa la última.', sError));
  });
}

function cargar() {
  var asset = String(txtAsset.getValue() || '').trim();
  if (!asset) { lblCarga.setValue('Escriba la ruta del asset.'); return; }
  lblCarga.setValue('Cargando tabla...');
  mostrarPanel(pnlOpc, false);
  ee.FeatureCollection(asset).evaluate(function (fc, err) {
    if (err) { lblCarga.setValue('No se pudo leer el asset: ' + err); return; }
    if (!fc.features.length) { lblCarga.setValue('La tabla está vacía.'); return; }
    feats = fc.features.map(function (f) { return f.properties; });
    var p0 = feats[0];
    var campos = Object.keys(p0).sort();
    var items = [SIN_CAMPO].concat(campos);
    [selMapa, selRef, selArea].forEach(function (s) { s.items().reset(items); });
    selMapa.setValue(primerCampo(p0, CAMPOS_MAPA) || SIN_CAMPO, false);
    selRef.setValue(primerCampo(p0, CAMPOS_REF) || SIN_CAMPO, false);
    selArea.setValue(primerCampo(p0, CAMPOS_AREA) || SIN_CAMPO, false);

    // Nombres sugeridos: configuración de la Fase 2, nombre del mapa, nombre de referencia
    nombresIni = {};
    var cm = selMapa.getValue(), cn = primerCampo(p0, CAMPOS_NOMBRE);
    feats.forEach(function (pr) {
      if (cn && !vacio(pr[cm]) && nombresIni[String(Number(pr[cm]))] === undefined) {
        nombresIni[String(Number(pr[cm]))] = String(pr[cn]);
      }
      if (!vacio(pr.NOMBRE_REF) && !vacio(pr.CLASE_REF) && nombresIni[String(Number(pr.CLASE_REF))] === undefined) {
        nombresIni[String(Number(pr.CLASE_REF))] = String(pr.NOMBRE_REF);
      }
    });
    if (p0.CONFIG_JSON) {
      try {
        var ley = JSON.parse(p0.CONFIG_JSON).leyenda || {};
        Object.keys(ley).forEach(function (k) { if (ley[k]) nombresIni[k] = ley[k]; });
      } catch (e) {}
    }
    filasClase = {};
    construirClases();
    lblCarga.setValue(feats.length + ' puntos cargados.');
    mostrarPanel(pnlOpc, true);
  });
}

btnCargar.onClick(cargar);
[selMapa, selRef, selArea].forEach(function (s) { s.onChange(construirClases); });

function calcular() {
  lblErr.setValue('');
  var cm = selMapa.getValue(), cr = selRef.getValue();
  if (cm === SIN_CAMPO || cr === SIN_CAMPO) { lblErr.setValue('Elija los campos de clase del mapa y de referencia.'); return; }
  var z = Z[Number(selNivel.getValue()).toFixed(2)] || Z[Number(selNivel.getValue())];
  var nivel = Number(selNivel.getValue());

  var areas = {}, errores = [];
  Object.keys(filasClase).forEach(function (k) {
    var f = filasClase[k];
    if (!f.area) return;
    var a = Number(String(f.area.getValue() || '').replace(',', '.'));
    if (!(a > 0)) errores.push('Falta el área (ha) del estrato ' + k + '.');
    else areas[k] = a;
  });
  if (errores.length) { lblErr.setValue(errores.join('\n')); return; }

  var pares = [], faltantes = [], resumen = {}, refAsignadas = {};
  Object.keys(areas).forEach(function (k) { resumen[k] = {total: 0, validos: 0, sinInterp: 0, noInterp: 0}; });
  feats.forEach(function (pr) {
    var m = Number(pr[cm]);
    var r = vacio(pr[cr]) ? -99 : Number(pr[cr]);
    var idc = primerCampo(pr, CAMPOS_ID);
    var id = idc ? pr[idc] : '?';
    if (vacio(pr[cm]) || isNaN(m)) { faltantes.push(id + ' (sin clase del mapa)'); return; }
    var c = resumen[String(m)] || (resumen[String(m)] = {total: 0, validos: 0, sinInterp: 0, noInterp: 0});
    c.total++;
    if (r === -99 || r === -1 || isNaN(r)) {
      if (r === -1) c.noInterp++; else c.sinInterp++;
      faltantes.push(id + (r === -1 ? ' (no interpretable)' : ' (sin interpretar)'));
      return;
    }
    c.validos++;
    refAsignadas[String(r)] = (refAsignadas[String(r)] || 0) + 1;
    pares.push([m, r]);
  });
  mostrarResumen(resumen, refAsignadas);
  var avisos = [];
  if (faltantes.length) {
    if (selFaltan.getValue() === 'detener') {
      lblErr.setValue('Hay ' + faltantes.length + ' puntos sin clase de referencia válida: ' +
                      faltantes.slice(0, 40).join(', ') + (faltantes.length > 40 ? '...' : '') +
                      '\nTermine la interpretación o elija "Excluirlos con advertencia". ' +
                      'El resumen por estrato está en el panel de la derecha.');
      return;
    }
    avisos.push('Se excluyeron ' + faltantes.length + ' puntos sin clase de referencia válida; ' +
                'esto puede sesgar los resultados si no son aleatorios.');
  }
  // Estratos sin ningún punto interpretado: explicar qué pasa con sus puntos
  var vacios = Object.keys(areas).filter(function (k) { return resumen[k].validos === 0; });
  var excluidos = [];
  if (vacios.length) {
    var explicacion = vacios.map(function (k) {
      var c = resumen[k];
      return 'El estrato ' + k + ' (' + nombre(k) + ') no tiene puntos interpretados: de sus ' + c.total +
             ' puntos, ' + c.sinInterp + (c.sinInterp === 1 ? ' está' : ' están') + ' sin interpretar y ' +
             c.noInterp + (c.noInterp === 1 ? ' es no interpretable.' : ' son no interpretables.');
    }).join('\n');
    if (selVacios.getValue() !== 'omitir') {
      lblErr.setValue(explicacion + '\nEl estrato es la clase que asignó el MAPA (campo ' + cm + '), no la ' +
        'clase que se asignó en la interpretación: como la interpretación es ciega, puede haber ' +
        'interpretado puntos como clase ' + vacios.join(', ') + ' que en el mapa pertenecen a otro estrato. ' +
        'Interprete al menos dos puntos de cada estrato (lo ideal es todos) y vuelva a cargar el avance ' +
        'más reciente, o elija "Calcular sin esos estratos".');
      return;
    }
    var aTotal = 0, aExcl = 0;
    Object.keys(areas).forEach(function (k) { aTotal += areas[k]; });
    vacios.forEach(function (k) {
      aExcl += areas[k];
      excluidos.push({codigo: k, nombre: nombre(k), area: areas[k]});
      delete areas[k];
    });
    if (Object.keys(areas).length === 0) { lblErr.setValue('Ningún estrato tiene puntos interpretados.'); return; }
    avisos.unshift('RESULTADOS INCOMPLETOS. Se excluyeron del análisis ' + vacios.length +
      (vacios.length === 1 ? ' estrato' : ' estratos') + ' sin puntos interpretados: ' +
      excluidos.map(function (e) { return e.codigo + ' · ' + e.nombre + ' (' + e.area.toFixed(1) + ' ha)'; }).join(', ') +
      ', que suman ' + aExcl.toFixed(1) + ' ha (' + (100 * aExcl / aTotal).toFixed(1) + ' % del mapa). ' +
      'Las áreas y exactitudes describen solo el resto del mapa (' + (aTotal - aExcl).toFixed(1) + ' ha); ' +
      'la exactitud de usuario de ' + (vacios.length === 1 ? 'esa clase' : 'esas clases') + ' no se puede estimar.');
    lblErr.setValue(explicacion + '\nSe calculó sin ' + (vacios.length === 1 ? 'ese estrato' : 'esos estratos') +
                    ': vea el aviso en los resultados.');
  }
  var r;
  try { r = analisisOlofsson(areas, pares, z); }
  catch (e) { lblErr.setValue(e.message); return; }
  mostrarResultados(r, avisos.concat(r.avisos), nivel, excluidos);
}
btnCalcular.onClick(calcular);


// =============================================================================
// 4. RESULTADOS
// =============================================================================
function nombre(c) {
  var f = filasClase[String(c)];
  return f ? (f.nombre.getValue() || ('Clase ' + c)) : ('Clase ' + c);
}

function tabla(filas, titulo) {
  pnlRes.add(ui.Label(titulo, sSeccion));
  pnlRes.add(ui.Chart(filas, 'Table').setOptions({allowHtml: false}));
}

function mostrarResumen(resumen, refAsignadas) {
  pnlRes.clear();
  pnlRes.add(ui.Label('Resumen de los puntos', sTitulo));
  var filas = [['Estrato (clase del mapa)', 'Puntos', 'Interpretados', 'Sin interpretar', 'No interpretables']];
  Object.keys(resumen).sort(function (a, b) { return Number(a) - Number(b); }).forEach(function (k) {
    var c = resumen[k];
    filas.push([k + ' · ' + nombre(k), c.total, c.validos, c.sinInterp, c.noInterp]);
  });
  tabla(filas, 'Puntos por estrato del mapa');
  var filasR = [['Clase de referencia asignada', 'Puntos']];
  Object.keys(refAsignadas).sort(function (a, b) { return Number(a) - Number(b); }).forEach(function (k) {
    filasR.push([k + ' · ' + nombre(k), refAsignadas[k]]);
  });
  if (filasR.length > 1) tabla(filasR, 'Puntos por clase de referencia (interpretación)');
}

function mostrarResultados(r, avisos, nivel, excluidos) {
  excluidos = excluidos || [];
  var pct = Math.round(nivel * 100) + ' %';
  pnlRes.add(ui.Label('Resultados (Olofsson et al., 2014)', sTitulo));
  var n = r.estratos.reduce(function (s, i) { return s + r.ni[i]; }, 0);
  pnlRes.add(ui.Label('Puntos analizados: ' + n + ' · Área ' + (excluidos.length ? 'analizada' : 'total del mapa') +
                      ': ' + r.A.toFixed(2) +
                      ' ha · Intervalos de confianza al ' + pct, sNota));
  avisos.forEach(function (a) { pnlRes.add(ui.Label('Aviso: ' + a, sError)); });
  pnlRes.add(ui.Label('Exactitud global: ' + r.OA.toFixed(3) + ' ± ' + (r.z * r.seOA).toFixed(3) +
                      ' (error estándar ' + r.seOA.toFixed(4) + ')', sOk));

  var enc = ['Mapa \\ Referencia'].concat(r.clases.map(nombre)).concat(['Total (n_i)']);
  var filas = [enc];
  r.estratos.forEach(function (i) {
    filas.push([nombre(i)].concat(r.clases.map(function (j) { return r.n[i][j]; })).concat([r.ni[i]]));
  });
  tabla(filas, 'Matriz de error en número de puntos');

  enc = ['Mapa \\ Referencia'].concat(r.clases.map(nombre)).concat(['Total (W_i)']);
  filas = [enc];
  r.estratos.forEach(function (i) {
    filas.push([nombre(i)].concat(r.clases.map(function (j) { return Number(r.p[i][j].toFixed(4)); }))
               .concat([Number(r.W[i].toFixed(4))]));
  });
  filas.push(['Total'].concat(r.clases.map(function (j) { return Number(r.pcol[j].toFixed(4)); })).concat([1]));
  tabla(filas, 'Matriz de error en proporción de área (p_ij)');

  filas = [['Clase', 'Área en el mapa (ha)', 'Área estimada (ha)', 'Error estándar (ha)',
            'IC ' + pct + ' ± (ha)', 'IC inferior (ha)', 'IC superior (ha)']];
  r.clases.forEach(function (j) {
    var am = r.estratos.indexOf(j) >= 0 ? r.A * r.W[j] : 0;
    filas.push([nombre(j), Number(am.toFixed(1)), Number(r.areaEst[j].toFixed(1)),
                Number(r.seArea[j].toFixed(1)), Number(r.icArea[j].toFixed(1)),
                Number((r.areaEst[j] - r.icArea[j]).toFixed(1)),
                Number((r.areaEst[j] + r.icArea[j]).toFixed(1))]);
  });
  tabla(filas, 'Áreas estimadas');

  filas = [['Clase', 'Exactitud de usuario', 'IC ±', 'Exactitud de productor', 'IC ±']];
  r.clases.forEach(function (j) {
    var enMapa = r.estratos.indexOf(j) >= 0;
    filas.push([nombre(j),
                enMapa ? f2(r.UA[j], 3) : 'no está en el mapa', enMapa ? f2(r.z * r.seUA[j], 3) : '—',
                enMapa ? f2(r.PA[j], 3) : 'no está en el mapa', enMapa ? f2(r.z * r.sePA[j], 3) : '—']);
  });
  tabla(filas, 'Exactitud de usuario y de productor');

  var datos = [['Clase', 'Área en el mapa', 'Área estimada']];
  r.clases.forEach(function (j) {
    var am = r.estratos.indexOf(j) >= 0 ? r.A * r.W[j] : 0;
    datos.push([nombre(j), am, r.areaEst[j]]);
  });
  pnlRes.add(ui.Chart(datos, 'ColumnChart').setOptions({
    title: 'Área en el mapa y área estimada (ha)', vAxis: {title: 'ha'},
    colors: ['#9aa5b1', '#1b4332']}));

  // Tabla de resultados para descargar o exportar
  var filasExp = [];
  function filaExp(seccion, clase, valor, se, ic) {
    filasExp.push(ee.Feature(null, {
      Seccion: seccion, Clase: clase, Valor: valor, Error_estandar: se,
      IC_mas_menos: ic, IC_inferior: valor - ic, IC_superior: valor + ic, Nivel_confianza: nivel}));
  }
  r.clases.forEach(function (j) { filaExp('Area_estimada_ha', nombre(j), r.areaEst[j], r.seArea[j], r.icArea[j]); });
  r.estratos.forEach(function (j) {
    filaExp('Exactitud_usuario', nombre(j), r.UA[j], r.seUA[j], r.z * r.seUA[j]);
    if (!isNaN(r.PA[j])) filaExp('Exactitud_productor', nombre(j), r.PA[j], r.sePA[j], r.z * r.sePA[j]);
  });
  filaExp('Exactitud_global', 'Todas', r.OA, r.seOA, r.z * r.seOA);
  r.estratos.forEach(function (i) {
    r.clases.forEach(function (j) {
      filasExp.push(ee.Feature(null, {Seccion: 'Matriz_conteos', Clase: nombre(i) + ' -> ' + nombre(j), Valor: r.n[i][j]}));
      filasExp.push(ee.Feature(null, {Seccion: 'Matriz_proporciones', Clase: nombre(i) + ' -> ' + nombre(j), Valor: r.p[i][j]}));
    });
  });
  excluidos.forEach(function (e) {
    filasExp.push(ee.Feature(null, {Seccion: 'Estrato_excluido_sin_puntos', Clase: e.codigo + ' · ' + e.nombre,
                                    Valor: e.area}));
  });
  var resultados = ee.FeatureCollection(filasExp);
  var cols = ['Seccion', 'Clase', 'Valor', 'Error_estandar', 'IC_mas_menos', 'IC_inferior', 'IC_superior', 'Nivel_confianza'];
  var lblLink = ui.Label('Preparando descarga...', sNota);
  pnlRes.add(ui.Label('Descargas', sSeccion)).add(lblLink);
  resultados.getDownloadURL('csv', cols, 'Fase3_resultados_olofsson', function (url, err) {
    if (err) { lblLink.setValue('Error al preparar la descarga: ' + err); return; }
    lblLink.setValue('⬇ Descargar resultados (CSV)');
    lblLink.setUrl(url);
  });
  var lblMsg = ui.Label('', sNota);
  pnlRes.add(ui.Button({label: 'Exportar resultados a Google Drive (Tasks)', onClick: function () {
    try {
      Export.table.toDrive({collection: resultados, description: 'Fase3_resultados_olofsson',
                            fileFormat: 'CSV', selectors: cols});
      lblMsg.setValue('Tarea creada: ábrala en la pestaña "Tasks" y pulse "Run".');
    } catch (e) {
      lblMsg.setValue('No se pudo exportar (en una app publicada no se permite): use la descarga.');
    }
  }})).add(lblMsg);
}