/*******************************************************************************
 *  APP – MUESTREO ALEATORIO ESTRATIFICADO, FASE 1 (Olofsson et al., 2014)
 *  Google Earth Engine (Code Editor y GEE Apps)
 *
 *  Equivale a la caja de herramientas MuestreoOlofsson.pyt de ArcGIS Pro,
 *  pero con interfaz gráfica y recibiendo un ASSET:
 *    - ráster de clases (Image)         → puntos en el centro de píxel, sin repetición
 *    - polígonos con campo de clase      → puntos aleatorios dentro de cada clase
 *      (FeatureCollection / tabla)
 *
 *  Calcula: área por estrato, Wh = Ah/A, Sh = sqrt(Ui(1-Ui)),
 *           n = (Σ Wh·Sh)² / ( S(Ô)² + Σ Wh·Sh² / N )   (ec. 13; N solo en ráster)
 *           asignación (mínimo+proporcional, proporcional, igual, Neyman).
 *
 *  Salidas: asset de puntos (Tasks), y descargas CSV / SHP / KML / GeoJSON.
 *  Nota: en una app PUBLICADA, Earth Engine no permite Export.*; ahí se usan
 *        las descargas. La exportación a asset funciona desde el Code Editor.
 ******************************************************************************/


// =============================================================================
// 1. CÁLCULOS DEL DISEÑO (independientes de Earth Engine)
// =============================================================================
// <calc>
function suma(a) { var s = 0; for (var i = 0; i < a.length; i++) s += a[i]; return s; }

// Redondeo por mayor resto: los enteros suman exactamente "total"
function redondearMayorResto(valores, total) {
  var base = valores.map(function (v) { return Math.floor(v); });
  var falta = total - suma(base);
  var orden = valores.map(function (v, i) { return {i: i, r: v - Math.floor(v)}; })
    .sort(function (a, b) { return (b.r - a.r) || (a.i - b.i); });
  for (var k = 0; k < falta; k++) base[orden[k % orden.length].i] += 1;
  return base;
}

// conteos: píxeles por clase (ráster) o null (polígonos: población infinita)
function calcularDiseno(clases, areasHa, conteos, U, se, metodo, minimo) {
  var avisos = [];
  var k = clases.length;
  var A = suma(areasHa);
  var N = conteos ? suma(conteos) : Infinity;
  var W = areasHa.map(function (a) { return a / A; });
  var S = U.map(function (u) { return Math.sqrt(u * (1 - u)); });

  var sumWS = 0, sumWS2 = 0;
  for (var i = 0; i < k; i++) { sumWS += W[i] * S[i]; sumWS2 += W[i] * S[i] * S[i]; }
  var nFormula = Math.pow(sumWS, 2) / (se * se + (isFinite(N) ? sumWS2 / N : 0));
  var n = Math.ceil(nFormula - 1e-9);

  var nh;
  if (metodo === 'proporcional') {
    nh = redondearMayorResto(W.map(function (w) { return n * w; }), n);
  } else if (metodo === 'igual') {
    nh = redondearMayorResto(W.map(function () { return n / k; }), n);
  } else if (metodo === 'neyman') {
    nh = redondearMayorResto(W.map(function (w, j) { return n * w * S[j] / sumWS; }), n);
  } else { // minimo_proporcional (recomendado por Olofsson)
    if (minimo * k >= n) {
      avisos.push('n = ' + n + ' no alcanza para ' + minimo + ' puntos en cada una de las ' +
                  k + ' clases; se asignan ' + minimo + ' por clase (n = ' + (minimo * k) + ').');
      nh = clases.map(function () { return minimo; });
    } else {
      var fijo = clases.map(function () { return false; });
      var cambio = true;
      while (cambio) {
        cambio = false;
        var restante = n - minimo * fijo.filter(Boolean).length;
        var sumWlibre = 0;
        for (var j = 0; j < k; j++) if (!fijo[j]) sumWlibre += W[j];
        for (var j2 = 0; j2 < k; j2++) {
          if (!fijo[j2] && restante * W[j2] / sumWlibre < minimo) { fijo[j2] = true; cambio = true; }
        }
      }
      var libres = [];
      for (var m = 0; m < k; m++) if (!fijo[m]) libres.push(m);
      var restanteFinal = n - minimo * (k - libres.length);
      var sumWl = suma(libres.map(function (ix) { return W[ix]; }));
      var reparto = redondearMayorResto(
        libres.map(function (ix) { return restanteFinal * W[ix] / sumWl; }), restanteFinal);
      nh = clases.map(function () { return minimo; });
      libres.forEach(function (ix, p) { nh[ix] = reparto[p]; });
    }
  }

  if (conteos) {
    for (var q = 0; q < k; q++) {
      if (nh[q] > conteos[q]) {
        avisos.push('La clase ' + clases[q] + ' solo tiene ' + conteos[q] +
                    ' píxeles; nh se redujo de ' + nh[q] + ' a ' + conteos[q] + '.');
        nh[q] = conteos[q];
      }
    }
  }

  var V = 0, seUi = [];
  for (var r = 0; r < k; r++) {
    var v = nh[r] > 1 ? U[r] * (1 - U[r]) / (nh[r] - 1) : NaN;
    V += W[r] * W[r] * v;
    seUi.push(Math.sqrt(v));
  }

  return {W: W, U: U, S: S, nFormula: nFormula, n: n, nh: nh, nTotal: suma(nh),
          seGlobalEsperado: Math.sqrt(V), seUi: seUi, A: A, N: N, avisos: avisos};
}

// Convierte "0,85" o "0.85" en número
function leerNumero(txt) {
  if (txt === undefined || txt === null) return NaN;
  return parseFloat(String(txt).replace(',', '.'));
}
// </calc>


// =============================================================================
// 2. INTERFAZ (Earth Engine)
// =============================================================================
if (typeof ee !== 'undefined') {

  var PALETA = ['1a7a1a', 'e31a1c', 'ffd700', '2b83ba', 'c8b88a', '984ea3', 'ff7f00',
                'a65628', 'f781bf', '4daf4a', '377eb8', '999999', '66c2a5', 'fc8d62'];
  var CAMPOS_SALIDA = ['ID', 'CLASE_MAPA', 'NOMBRE', 'PESO_WH', 'AREA_HA', 'NH',
                       'LON', 'LAT', 'X', 'Y', 'CLASE_REF', 'OBS'];
  var CAMPOS_DISENO = ['CLASE', 'NOMBRE', 'AREA_HA', 'PIXELES', 'WH', 'UI', 'SH', 'NH',
                       'SE_UI_ESP', 'N_FORMULA', 'N_TOTAL', 'SE_OBJETIVO', 'SE_GLOBAL_ESP',
                       'METODO', 'MINIMO', 'SEMILLA'];

  // Estado de la app
  var est = {tipo: null, id: null, campo: null, banda: null,
             clases: [], areasHa: [], conteos: null,
             filasUi: [], puntos: null, diseno: null};

  // ---------- Estilos ----------
  var sTitulo = {fontSize: '20px', fontWeight: 'bold', margin: '8px 8px 0 8px'};
  var sSeccion = {fontSize: '14px', fontWeight: 'bold', margin: '14px 8px 4px 8px', color: '1a5e1a'};
  var sNota = {fontSize: '11px', color: '666666', margin: '0 8px 4px 8px'};
  var sError = {fontSize: '12px', color: 'b00020', margin: '4px 8px', whiteSpace: 'pre'};
  var sOk = {fontSize: '12px', color: '1a5e1a', margin: '4px 8px', whiteSpace: 'pre'};

  function fila(widgets) {
    return ui.Panel(widgets, ui.Panel.Layout.flow('horizontal'), {margin: '0 0 0 0'});
  }

  // ---------- Panel principal ----------
  var panel = ui.Panel({style: {width: '420px', padding: '4px'}});
  panel.add(ui.Label('Muestreo estratificado – Olofsson (Fase 1)', sTitulo));
  panel.add(ui.Label('Diseño de muestreo aleatorio estratificado para evaluar la exactitud ' +
                     'y estimar áreas (Olofsson et al., 2014).', sNota));

  // 1. Asset de entrada
  panel.add(ui.Label('1. Mapa clasificado (asset)', sSeccion));
  var txtAsset = ui.Textbox({placeholder: 'projects/mi-proyecto/assets/mi_mapa',
                             style: {width: '390px'}});
  var btnCargar = ui.Button({label: 'Cargar asset', style: {stretch: 'horizontal'}});
  panel.add(txtAsset).add(btnCargar);
  panel.add(ui.Label('Ráster de enteros (Image) o polígonos con un campo de clase ' +
                     '(FeatureCollection, p. ej. un shapefile subido).', sNota));
  var lblAsset = ui.Label('', sNota);
  panel.add(lblAsset);

  // Campo/banda + exclusiones (se llenan al cargar)
  var selCampo = ui.Select({placeholder: 'Campo / banda de clase', style: {width: '200px'}});
  var txtExcluir = ui.Textbox({placeholder: 'Ej: 0, 255', style: {width: '150px'}});
  var btnLeer = ui.Button({label: 'Leer clases y calcular áreas', style: {stretch: 'horizontal'}});
  var pnlCampo = ui.Panel([
    fila([ui.Label('Campo / banda:', {width: '120px'}), selCampo]),
    fila([ui.Label('Clases a excluir:', {width: '120px'}), txtExcluir]),
    btnLeer
  ], null, {shown: false});
  panel.add(pnlCampo);

  // 2. Tabla de Ui
  panel.add(ui.Label('2. Exactitud de usuario esperada (Ui)', sSeccion));
  panel.add(ui.Label('Tu mejor conjetura por clase. Olofsson usa 0,90–0,95 en clases estables, ' +
                     '0,70 en pérdida y 0,60 en ganancia. Un Ui menor da más puntos.', sNota));
  var pnlUi = ui.Panel();
  pnlUi.add(ui.Label('Carga un asset para ver sus clases.', sNota));
  panel.add(pnlUi);

  // 3. Parámetros
  panel.add(ui.Label('3. Parámetros', sSeccion));
  var txtSE = ui.Textbox({value: '0.01', style: {width: '70px'}});
  var selMetodo = ui.Select({
    items: [{label: 'Mínimo + proporcional (recomendado)', value: 'minimo_proporcional'},
            {label: 'Proporcional al área', value: 'proporcional'},
            {label: 'Igual por clase', value: 'igual'},
            {label: 'Neyman (óptima)', value: 'neyman'}],
    value: 'minimo_proporcional', style: {width: '240px'}});
  var txtMin = ui.Textbox({value: '50', style: {width: '70px'}});
  var txtSemilla = ui.Textbox({value: '12345', style: {width: '70px'}});
  panel.add(fila([ui.Label('S(Ô) objetivo:', {width: '120px'}), txtSE]));
  panel.add(fila([ui.Label('Asignación:', {width: '120px'}), selMetodo]));
  panel.add(fila([ui.Label('Mínimo por clase:', {width: '120px'}), txtMin]));
  panel.add(fila([ui.Label('Semilla:', {width: '120px'}), txtSemilla]));

  var btnCalcular = ui.Button({label: '▶ Calcular diseño y generar puntos',
                               style: {stretch: 'horizontal', fontWeight: 'bold'}});
  panel.add(btnCalcular);

  // 4. Resultados
  panel.add(ui.Label('4. Resultados', sSeccion));
  var pnlRes = ui.Panel();
  panel.add(pnlRes);

  // 5. Salidas
  panel.add(ui.Label('5. Guardar', sSeccion));
  var txtSalida = ui.Textbox({placeholder: 'projects/mi-proyecto/assets/puntos_olofsson',
                             style: {width: '390px'}});
  var btnExportar = ui.Button({label: 'Exportar puntos y diseño a asset (Tasks)',
                               style: {stretch: 'horizontal'}});
  var pnlDescargas = ui.Panel();
  panel.add(txtSalida).add(btnExportar).add(pnlDescargas);

  ui.root.insert(0, panel);
  Map.setOptions('HYBRID');

  // ---------- Utilidades ----------
  function mensaje(contenedor, texto, estilo) {
    contenedor.clear();
    contenedor.add(ui.Label(texto, estilo || sNota));
  }

  function ordenarClases(a, b) {
    var na = Number(a), nb = Number(b);
    if (!isNaN(na) && !isNaN(nb)) return na - nb;
    return String(a).localeCompare(String(b));
  }

  function listaExcluir() {
    var out = [];
    String(txtExcluir.getValue() || '').split(/[,;\s]+/).forEach(function (t) {
      if (t === '') return;
      out.push(t);
      if (!isNaN(Number(t))) out.push(Number(t));
    });
    return out;
  }

  function capasLimpiar() { Map.layers().reset(); }

  function colorDe(i) { return PALETA[i % PALETA.length]; }

  // ---------- Paso 1: cargar asset ----------
  btnCargar.onClick(function () {
    var id = String(txtAsset.getValue() || '').trim();
    if (!id) { lblAsset.setValue('Escribe la ruta del asset.'); return; }
    lblAsset.setValue('Leyendo el asset…');
    pnlCampo.style().set('shown', false);
    est.id = id; est.clases = []; est.puntos = null;
    pnlUi.clear(); pnlRes.clear(); pnlDescargas.clear();
    capasLimpiar();

    ee.data.getAsset(id, function (info, error) {
      if (error || !info) {
        lblAsset.setValue('❌ No se pudo leer el asset: ' + (error || 'no existe') +
                          '\nRevisa la ruta y que el asset sea legible (compartido).');
        return;
      }
      var tipo = String(info.type).toUpperCase();
      if (tipo === 'IMAGE') {
        est.tipo = 'imagen';
        ee.Image(id).bandNames().evaluate(function (bandas, e2) {
          if (e2) { lblAsset.setValue('❌ ' + e2); return; }
          selCampo.items().reset(bandas);
          selCampo.setValue(bandas[0], false);
          txtExcluir.setValue('0');
          lblAsset.setValue('Ráster con ' + bandas.length + ' banda(s). Elige la banda de clases. ' +
                            'Si 0 es NoData puedes dejarlo en exclusiones.');
          pnlCampo.style().set('shown', true);
          Map.centerObject(ee.Image(id).geometry());
        });
      } else if (tipo === 'TABLE' || tipo === 'FEATURE_COLLECTION') {
        est.tipo = 'vector';
        var fc = ee.FeatureCollection(id);
        fc.first().propertyNames().evaluate(function (props, e2) {
          if (e2) { lblAsset.setValue('❌ ' + e2); return; }
          props = props.filter(function (p) { return p.indexOf('system:') !== 0; }).sort();
          selCampo.items().reset(props);
          var sugerido = props.filter(function (p) { return /clas|class|cob|leyen|code|cod/i.test(p); })[0];
          selCampo.setValue(sugerido || props[0], false);
          txtExcluir.setValue('');
          lblAsset.setValue('Polígonos. Elige el campo que tiene la clase.');
          pnlCampo.style().set('shown', true);
          Map.centerObject(fc);
          Map.addLayer(fc.style({color: '333333', fillColor: '00000000', width: 1}), {}, 'Polígonos');
        });
      } else {
        lblAsset.setValue('❌ Tipo de asset no soportado: ' + info.type +
                          '. Usa una imagen o una tabla de polígonos.');
      }
    });
  });

  // ---------- Paso 1b: leer clases y áreas ----------
  btnLeer.onClick(function () {
    var campo = selCampo.getValue();
    if (!campo) { lblAsset.setValue('Elige el campo / banda de clase.'); return; }
    est.campo = campo;
    est.puntos = null;
    pnlRes.clear(); pnlDescargas.clear();
    mensaje(pnlUi, 'Calculando áreas por clase… (en mapas grandes puede tardar)');
    var excl = listaExcluir();

    if (est.tipo === 'imagen') {
      var original = ee.Image(est.id).select(campo);
      var proj = original.projection();
      var mapa = original.rename('clase').toInt();
      var exclNum = excl.filter(function (x) { return typeof x === 'number'; });
      if (exclNum.length) {
        mapa = mapa.updateMask(mapa.remap(exclNum, exclNum.map(function () { return 0; }), 1));
      }
      est.mapa = mapa; est.proj = proj; est.region = original.geometry();

      ee.Image.pixelArea().divide(1e4)
        .addBands(ee.Image.constant(1))
        .addBands(mapa)
        .reduceRegion({
          reducer: ee.Reducer.sum().unweighted().repeat(2).group({groupField: 2, groupName: 'clase'}),
          geometry: est.region, crs: proj, maxPixels: 1e13, tileScale: 4
        })
        .evaluate(function (res, error) {
          if (error) {
            mensaje(pnlUi, '❌ Error al calcular áreas: ' + error +
                    '\nSi el mapa es muy grande, ejecútalo desde el Code Editor.', sError);
            return;
          }
          var g = res.groups.sort(function (a, b) { return a.clase - b.clase; });
          est.clases = g.map(function (x) { return x.clase; });
          est.areasHa = g.map(function (x) { return x.sum[0]; });
          est.conteos = g.map(function (x) { return Math.round(x.sum[1]); });
          construirTablaUi();
          mostrarMapa();
        });

    } else {
      var fc = ee.FeatureCollection(est.id).filter(ee.Filter.notNull([campo]));
      if (excl.length) fc = fc.filter(ee.Filter.inList(campo, excl).not());
      est.fc = fc;
      fc.map(function (f) { return f.set('_AREA_HA', f.geometry().area(1).divide(1e4)); })
        .reduceColumns({
          reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'clase'}),
          selectors: ['_AREA_HA', campo]
        })
        .evaluate(function (res, error) {
          if (error) { mensaje(pnlUi, '❌ Error al calcular áreas: ' + error, sError); return; }
          var g = res.groups.sort(function (a, b) { return ordenarClases(a.clase, b.clase); });
          est.clases = g.map(function (x) { return x.clase; });
          est.areasHa = g.map(function (x) { return x.sum; });
          est.conteos = null;
          construirTablaUi();
          mostrarMapa();
        });
    }
  });

  // ---------- Tabla editable de Ui ----------
  function construirTablaUi() {
    pnlUi.clear();
    est.filasUi = [];
    if (est.clases.length === 0) { mensaje(pnlUi, '❌ No se encontraron clases válidas.', sError); return; }
    var A = suma(est.areasHa);
    pnlUi.add(fila([
      ui.Label('Clase', {width: '50px', fontWeight: 'bold'}),
      ui.Label('Nombre (opcional)', {width: '140px', fontWeight: 'bold'}),
      ui.Label('Área %', {width: '55px', fontWeight: 'bold'}),
      ui.Label('Ui', {width: '60px', fontWeight: 'bold'})
    ]));
    est.clases.forEach(function (c, i) {
      var txtNombre = ui.Textbox({placeholder: '—', style: {width: '140px'}});
      var txtU = ui.Textbox({value: '0.85', style: {width: '60px'}});
      pnlUi.add(fila([
        ui.Label(String(c), {width: '50px', color: colorDe(i), fontWeight: 'bold'}),
        txtNombre,
        ui.Label((100 * est.areasHa[i] / A).toFixed(2), {width: '55px'}),
        txtU
      ]));
      est.filasUi.push({nombre: txtNombre, u: txtU});
    });
    pnlUi.add(ui.Label(est.clases.length + ' clases · ' + A.toFixed(1) + ' ha en total' +
                       (est.conteos ? ' · ' + suma(est.conteos) + ' píxeles' : ''), sNota));
  }

  function mostrarMapa() {
    capasLimpiar();
    var pal = est.clases.map(function (c, i) { return colorDe(i); });
    if (est.tipo === 'imagen') {
      var idx = est.mapa.remap(est.clases, est.clases.map(function (c, i) { return i; }));
      Map.addLayer(idx, {min: 0, max: est.clases.length - 1, palette: pal}, 'Mapa clasificado');
    } else {
      var capas = est.clases.map(function (c, i) {
        return est.fc.filter(ee.Filter.eq(est.campo, c))
          .style({color: pal[i], fillColor: pal[i] + '88', width: 1});
      });
      Map.addLayer(ee.ImageCollection(capas).mosaic(), {}, 'Mapa clasificado');
    }
  }

  // ---------- Paso 2: diseño y puntos ----------
  btnCalcular.onClick(function () {
    if (!est.clases.length) { mensaje(pnlRes, 'Primero carga el asset y lee las clases.', sError); return; }

    // Validar entradas
    var errores = [];
    var U = est.filasUi.map(function (f, i) {
      var u = leerNumero(f.u.getValue());
      if (!(u > 0 && u < 1)) errores.push('Ui de la clase ' + est.clases[i] + ' debe estar entre 0 y 1.');
      return u;
    });
    var se = leerNumero(txtSE.getValue());
    var minimo = parseInt(txtMin.getValue(), 10);
    var semilla = parseInt(txtSemilla.getValue(), 10);
    var metodo = selMetodo.getValue();
    if (!(se > 0 && se < 1)) errores.push('S(Ô) debe estar entre 0 y 1 (p. ej. 0.01).');
    if (!(minimo >= 0)) errores.push('El mínimo por clase debe ser un entero ≥ 0.');
    if (isNaN(semilla)) errores.push('La semilla debe ser un entero.');
    if (errores.length) { mensaje(pnlRes, '❌ ' + errores.join('\n❌ '), sError); return; }

    var nombres = est.filasUi.map(function (f) { return String(f.nombre.getValue() || ''); });
    var d = calcularDiseno(est.clases, est.areasHa, est.conteos, U, se, metodo, minimo);
    est.d = d; est.nombres = nombres; est.params = {se: se, metodo: metodo, minimo: minimo, semilla: semilla};

    // --- Tabla de resultados ---
    pnlRes.clear();
    var tabla = [['Clase', 'Nombre', 'Área (ha)', 'Wh', 'Ui', 'Sh', 'nh', 'SE(Ui)']];
    est.clases.forEach(function (c, i) {
      tabla.push([String(c), nombres[i], Number(est.areasHa[i].toFixed(1)), Number(d.W[i].toFixed(4)),
                  d.U[i], Number(d.S[i].toFixed(4)), d.nh[i], Number(d.seUi[i].toFixed(4))]);
    });
    pnlRes.add(ui.Chart(tabla, 'Table', {allowHtml: true}));
    pnlRes.add(ui.Label(
      'n por la fórmula: ' + d.nFormula.toFixed(2) + ' → ' + d.n + '\n' +
      'n total asignado: ' + d.nTotal + '\n' +
      'S(Ô) esperado con esta asignación: ' + d.seGlobalEsperado.toFixed(4) +
      (est.conteos ? '' : '\n(Polígonos: sin corrección por población finita)'), sOk));
    d.avisos.forEach(function (a) { pnlRes.add(ui.Label('⚠️ ' + a, sError)); });

    // --- Puntos ---
    var puntos;
    if (est.tipo === 'imagen') puntos = puntosRaster(d, nombres, semilla);
    else puntos = puntosVector(d, nombres, semilla);

    // IDs en orden aleatorio (interpretación ciega)
    var ord = puntos.randomColumn('_azar', semilla).sort('_azar');
    var lista = ord.toList(ord.size());
    puntos = ee.FeatureCollection(ee.List.sequence(0, ord.size().subtract(1)).map(function (i) {
      return ee.Feature(lista.get(i)).set('ID', ee.Number(i).add(1));
    })).select(CAMPOS_SALIDA);
    est.puntos = puntos;

    // --- Tabla de diseño ---
    est.diseno = ee.FeatureCollection(est.clases.map(function (c, i) {
      return ee.Feature(null, {
        CLASE: c, NOMBRE: nombres[i], AREA_HA: est.areasHa[i],
        PIXELES: est.conteos ? est.conteos[i] : -1,
        WH: d.W[i], UI: d.U[i], SH: d.S[i], NH: d.nh[i], SE_UI_ESP: d.seUi[i],
        N_FORMULA: d.n, N_TOTAL: d.nTotal, SE_OBJETIVO: se, SE_GLOBAL_ESP: d.seGlobalEsperado,
        METODO: metodo, MINIMO: minimo, SEMILLA: semilla
      });
    }));

    // --- Mapa ---
    mostrarMapa();
    var capas = est.clases.map(function (c, i) {
      return puntos.filter(ee.Filter.eq('CLASE_MAPA', c))
        .style({color: '000000', fillColor: colorDe(i), pointSize: 4, width: 1});
    });
    Map.addLayer(ee.ImageCollection(capas).mosaic(), {}, 'Puntos de muestreo');

    // --- Verificación: puntos generados por clase ---
    var lblConteo = ui.Label('Contando puntos generados…', sNota);
    pnlRes.add(lblConteo);
    puntos.aggregate_histogram('CLASE_MAPA').evaluate(function (h, e) {
      if (e) { lblConteo.setValue('❌ Error al generar puntos: ' + e); lblConteo.style().set(sError); return; }
      var partes = est.clases.map(function (c) { return c + ': ' + (h[String(c)] || 0); });
      lblConteo.setValue('Puntos generados → ' + partes.join(' · '));
    });

    prepararDescargas();
  });

  function puntosRaster(d, nombres, semilla) {
    var dW = {}, dA = {}, dN = {}, dNom = {};
    est.clases.forEach(function (c, i) {
      dW[c] = d.W[i]; dA[c] = est.areasHa[i]; dN[c] = d.nh[i]; dNom[c] = nombres[i];
    });
    var eW = ee.Dictionary(dW), eA = ee.Dictionary(dA), eN = ee.Dictionary(dN), eNom = ee.Dictionary(dNom);
    var proj = est.proj;
    return est.mapa.stratifiedSample({
      numPoints: 0, classBand: 'clase', region: est.region, projection: proj,
      seed: semilla, classValues: est.clases, classPoints: d.nh,
      dropNulls: true, geometries: true, tileScale: 4
    }).map(function (f) {
      var c = ee.Number(f.get('clase')).toInt();
      var k = c.format('%d');
      var xy = f.geometry().transform(proj, 1).coordinates();
      var ll = f.geometry().transform('EPSG:4326', 1).coordinates();
      return f.set({CLASE_MAPA: c, NOMBRE: eNom.get(k), PESO_WH: eW.get(k), AREA_HA: eA.get(k),
                    NH: eN.get(k), LON: ll.get(0), LAT: ll.get(1), X: xy.get(0), Y: xy.get(1),
                    CLASE_REF: -1, OBS: ''});
    });
  }

  function puntosVector(d, nombres, semilla) {
    var porClase = [];
    est.clases.forEach(function (c, i) {
      if (d.nh[i] <= 0) return;
      var region = est.fc.filter(ee.Filter.eq(est.campo, c)).geometry(1);
      // Las Fases 2 y 3 necesitan códigos numéricos: si el campo de clase es
      // texto (p. ej. "Manglar"), se usa el número de orden de la clase como
      // código y el texto como nombre (se conserva en CLASE_ORIGINAL).
      var num = Number(c);
      var esEntero = String(c).trim() !== '' && isFinite(num) && Math.round(num) === num;
      var codigo = esEntero ? num : i + 1;
      var nombre = nombres[i] || (esEntero ? '' : String(c));
      var pts = ee.FeatureCollection.randomPoints({
        region: region, points: d.nh[i], seed: semilla + i, maxError: 1
      }).map(function (f) {
        var ll = f.geometry().coordinates();
        return f.set({CLASE_MAPA: codigo, CLASE_ORIGINAL: c, NOMBRE: nombre,
                      PESO_WH: d.W[i], AREA_HA: est.areasHa[i],
                      NH: d.nh[i], LON: ll.get(0), LAT: ll.get(1), X: ll.get(0), Y: ll.get(1),
                      CLASE_REF: -1, OBS: ''});
      });
      porClase.push(pts);
    });
    return ee.FeatureCollection(porClase).flatten();
  }

  // ---------- Descargas ----------
  function prepararDescargas() {
    pnlDescargas.clear();
    pnlDescargas.add(ui.Label('Descargas (se generan al momento):', sNota));
    var fmts = [['CSV', 'CSV'], ['SHP', 'Shapefile'], ['KML', 'KML'], ['GeoJSON', 'GeoJSON']];
    var filaLinks = ui.Panel([], ui.Panel.Layout.flow('horizontal', true));
    pnlDescargas.add(filaLinks);
    fmts.forEach(function (f) {
      var lbl = ui.Label('⏳ ' + f[1], {margin: '2px 8px'});
      filaLinks.add(lbl);
      est.puntos.getDownloadURL(f[0], CAMPOS_SALIDA, 'puntos_olofsson', function (url, err) {
        if (err) { lbl.setValue('✖ ' + f[1]); return; }
        lbl.setValue('⬇ Puntos ' + f[1]); lbl.setUrl(url);
      });
    });
    var lblD = ui.Label('⏳ Tabla de diseño (CSV)', {margin: '2px 8px'});
    pnlDescargas.add(lblD);
    est.diseno.getDownloadURL('CSV', CAMPOS_DISENO, 'diseno_olofsson', function (url, err) {
      if (err) { lblD.setValue('✖ Tabla de diseño'); return; }
      lblD.setValue('⬇ Tabla de diseño (CSV)'); lblD.setUrl(url);
    });
  }

  // ---------- Exportar a asset ----------
  btnExportar.onClick(function () {
    if (!est.puntos) { mensaje(pnlDescargas, 'Primero genera los puntos (paso 3).', sError); return; }
    var destino = String(txtSalida.getValue() || '').trim();
    if (!destino) {
      pnlDescargas.add(ui.Label('Escribe la ruta del asset de salida.', sError));
      return;
    }
    // Earth Engine no exporta a asset tablas sin geometría: a cada fila del
    // diseño se le asigna el centroide del área de estudio.
    var centroide = (est.tipo === 'imagen')
      ? est.region.centroid(100)
      : est.fc.geometry(100).centroid(100);
    var disenoGeo = est.diseno.map(function (f) { return f.setGeometry(centroide); });
    try {
      Export.table.toAsset({collection: est.puntos, description: 'Puntos_Olofsson', assetId: destino});
      Export.table.toAsset({collection: disenoGeo, description: 'Diseno_Olofsson',
                            assetId: destino + '_diseno'});
      pnlDescargas.add(ui.Label('✅ Tareas creadas. Ve a la pestaña "Tasks" (arriba a la derecha) y ' +
                                'dale RUN a "Puntos_Olofsson" y "Diseno_Olofsson".', sOk));
    } catch (e) {
      pnlDescargas.add(ui.Label('❌ Desde una app publicada no se puede exportar a asset. ' +
                                'Usa las descargas o abre el script en el Code Editor.', sError));
    }
  });
}