/*******************************************************************************
 *  APP – INTERPRETACIÓN CIEGA, FASE 2: DISEÑO DE RESPUESTA (Olofsson et al., 2014)
 *  Google Earth Engine (Code Editor y GEE Apps)
 *
 *  Equivale a la herramienta «Fase 2 – Preparar interpretación» de ArcGIS Pro,
 *  pero la interpretación se hace en la misma aplicación. Todo se configura
 *  desde el panel; no hace falta editar el código.
 *
 *  1. Configuración: asset de puntos de la Fase 1, tipo de mapa (temático o
 *     de cambio), leyenda (se llena con las clases del mapa), coberturas y
 *     reglas de cambio, años de las imágenes y tamaño de la unidad.
 *  2. Interpretación ciega: los puntos se presentan en orden aleatorio con un
 *     ID ciego, sin mostrar el mapa ni la clase del mapa. Para cada punto se
 *     dibuja la unidad de evaluación sobre imágenes de referencia.
 *  3. Salida: tabla interpretada (CSV y asset) que es la entrada de la Fase 3.
 *     La tabla guarda también la configuración (CONFIG_JSON): para continuar
 *     otro día basta con indicar el avance exportado.
 *
 *  Acepta los puntos de la aplicación de muestreo (ID, CLASE_MAPA, NOMBRE) y
 *  los del script del piloto nacional (Punto_ID, Estrato_ID, Clase_Indicador).
 *
 *  IMPORTANTE: el avance vive en la página. Si la recarga, se pierde lo no
 *  exportado. Exporte o descargue el avance con frecuencia.
 *  En una app PUBLICADA, Earth Engine no permite Export.*: ahí use la descarga
 *  CSV (y súbala como asset de tabla para continuar).
 ******************************************************************************/


// =============================================================================
// 1. CONSTANTES
// =============================================================================
var SEMILLA_ORDEN = 2026;   // orden aleatorio de presentación (no cambiar entre sesiones)
var ZOOM = 17;
var NO_INTERP = 'No interpretable';
var CONFIANZAS = ['Alta', 'Media', 'Baja'];
var CAMPOS_ID = ['Punto_ID', 'ID', 'ID_PUNTO'];
var CAMPOS_MAPA = ['Estrato_ID', 'CLASE_MAPA'];
var CAMPOS_NOMBRE = ['NOMBRE', 'Clase_Indicador', 'NOMBRE_MAPA'];
var CAMPOS_NUEVOS = ['ID_CIEGO', 'COB_INICIAL', 'COB_FINAL', 'CLASE_REF', 'NOMBRE_REF',
                     'CONFIANZA', 'OBS', 'INTERPRETE', 'FECHA_INTERP', 'CONFIG_JSON'];


// =============================================================================
// 2. LÓGICA SIN EARTH ENGINE (reglas, orden ciego)
// =============================================================================
// <<LOGICA_INICIO>>
// Clase de referencia: null = falta información; undefined = sin regla
function claseReferencia(cfg, ci, cf, cl) {
  if (cfg.tipo !== 'cambio') {
    if (cl === null || cl === undefined || cl === '') return null;
    return cl === NO_INTERP ? -1 : Number(cl);
  }
  if (!ci || !cf) return null;
  if (ci === NO_INTERP || cf === NO_INTERP) return -1;
  for (var k = 0; k < cfg.reglas.length; k++) {
    if (cfg.reglas[k][0] === ci && cfg.reglas[k][1] === cf) return cfg.reglas[k][2];
  }
  return undefined;
}

function nombreClase(cfg, c) {
  if (c === -1) return 'No_interpretable';
  return cfg.leyenda[String(c)] || ('Clase_' + c);
}

// Generador pseudoaleatorio de Park y Miller (1988). Solo usa aritmética
// básica: el JavaScript de Earth Engine no tiene Math.imul.
function mulberry32(semilla) {
  var x = Math.abs(Math.floor(semilla)) % 2147483647;
  if (x === 0) x = 1;
  return function () {
    x = (x * 16807) % 2147483647;   // producto < 2^53: exacto en doble precisión
    return (x - 1) / 2147483646;
  };
}

// Orden aleatorio reproducible: oculta el estrato (la Fase 1 sale ordenada por clase)
function ordenCiego(lista, semilla) {
  lista = lista.slice().sort(function (a, b) { return a.pid < b.pid ? -1 : a.pid > b.pid ? 1 : 0; });
  var rnd = mulberry32(semilla);
  for (var i = lista.length - 1; i > 0; i--) {
    var j = Math.floor(rnd() * (i + 1));
    var t = lista[i]; lista[i] = lista[j]; lista[j] = t;
  }
  lista.forEach(function (p, k) { p.idc = k + 1; });
  return lista;
}

function primerCampo(props, candidatos) {
  for (var k = 0; k < candidatos.length; k++) { if (candidatos[k] in props) return candidatos[k]; }
  return null;
}
// <<LOGICA_FIN>>


// =============================================================================
// 3. IMÁGENES DE REFERENCIA
// =============================================================================
function landsat(anio, ventana, zona) {
  var ini = ee.Date.fromYMD(anio - ventana, 1, 1);
  var fin = ee.Date.fromYMD(anio + ventana + 1, 1, 1);
  function col(id, bandas) {
    return ee.ImageCollection(id).filterBounds(zona).filterDate(ini, fin)
      .map(function (img) {
        // Bits 0-4 de QA_PIXEL: relleno, nube dilatada, cirros, nube, sombra
        var ok = img.select('QA_PIXEL').bitwiseAnd(31).eq(0);
        return img.select(bandas, ['R', 'G', 'B', 'NIR', 'SWIR1'])
                  .multiply(0.0000275).add(-0.2).updateMask(ok);
      });
  }
  var b57 = ['SR_B3', 'SR_B2', 'SR_B1', 'SR_B4', 'SR_B5'];
  var b89 = ['SR_B4', 'SR_B3', 'SR_B2', 'SR_B5', 'SR_B6'];
  return col('LANDSAT/LT05/C02/T1_L2', b57)
    .merge(col('LANDSAT/LE07/C02/T1_L2', b57))
    .merge(col('LANDSAT/LC08/C02/T1_L2', b89))
    .merge(col('LANDSAT/LC09/C02/T1_L2', b89))
    .median();
}

// Sentinel-2: reflectancia de superficie (L2A) desde 2019, que es cuando su
// cobertura es global; antes se usa reflectancia de techo de atmósfera (L1C),
// disponible desde junio de 2015 y suficiente para interpretación visual.
var ANIO_MIN_S2 = 2016;
function sentinel2(anio, zona) {
  var cs = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
  var id = anio >= 2019 ? 'COPERNICUS/S2_SR_HARMONIZED' : 'COPERNICUS/S2_HARMONIZED';
  return ee.ImageCollection(id)
    .filterBounds(zona)
    .filterDate(ee.Date.fromYMD(anio, 1, 1), ee.Date.fromYMD(anio + 1, 1, 1))
    .linkCollection(cs, ['cs_cdf'])
    .map(function (img) { return img.updateMask(img.select('cs_cdf').gte(0.6)); })
    .select(['B4', 'B3', 'B2', 'B8', 'B11'])
    .median();
}

function nicfi(anio, zona) {
  return ee.ImageCollection('projects/planet-nicfi/assets/basemaps/americas')
    .filterBounds(zona)
    .filterDate(ee.Date.fromYMD(anio, 1, 1), ee.Date.fromYMD(anio + 1, 1, 1))
    .median();
}

var VIS_L_NAT = {bands: ['R', 'G', 'B'], min: 0, max: 0.18, gamma: 1.2};
var VIS_L_FAL = {bands: ['SWIR1', 'NIR', 'R'], min: 0, max: 0.4};
var VIS_S_NAT = {bands: ['B4', 'B3', 'B2'], min: 0, max: 2500, gamma: 1.2};
var VIS_S_FAL = {bands: ['B11', 'B8', 'B4'], min: 0, max: 4500};
var VIS_NICFI = {bands: ['R', 'G', 'B'], min: 64, max: 5454, gamma: 1.8};


// =============================================================================
// 4. ESTADO
// =============================================================================
var CFG = null;           // configuración activa
var puntos = [];          // {pid, lon, lat, props, clase, nombre}
var orden = [];           // puntos en orden ciego
var resp = {};            // respuestas por pid
var actual = 0;
var capas = [];
var campoId = null, campoMapa = null;


// =============================================================================
// 5. INTERFAZ – ESTILOS Y PANEL
// =============================================================================
var sTitulo = {fontSize: '20px', fontWeight: 'bold', margin: '8px 8px 0 8px'};
var sSeccion = {fontSize: '14px', fontWeight: 'bold', margin: '14px 8px 4px 8px', color: '1a5e1a'};
var sNota = {fontSize: '11px', color: '666666', margin: '0 8px 4px 8px'};
var sError = {fontSize: '12px', color: 'b00020', margin: '4px 8px', whiteSpace: 'pre-wrap'};
var sOk = {fontSize: '12px', color: '1a5e1a', margin: '4px 8px'};

function fila(widgets) { return ui.Panel(widgets, ui.Panel.Layout.flow('horizontal')); }
function etiqueta(t, ancho) { return ui.Label(t, {width: ancho || '120px'}); }
function mostrarPanel(p, si) { p.style().set('shown', si); }

var panel = ui.Panel({style: {width: '420px', padding: '4px'}});
panel.add(ui.Label('Interpretación ciega – Olofsson (Fase 2)', sTitulo));
panel.add(ui.Label('Asignación de la clase de referencia de cada punto de muestreo ' +
                   '(diseño de respuesta, Olofsson et al., 2014).', sNota));
var pnlConfig = ui.Panel();
var pnlInterp = ui.Panel([], null, {shown: false});
panel.add(pnlConfig).add(pnlInterp);
ui.root.insert(0, panel);
Map.setOptions('SATELLITE');


// =============================================================================
// 6. PANTALLA DE CONFIGURACIÓN
// =============================================================================
pnlConfig.add(ui.Label('1. Puntos de la Fase 1 (asset)', sSeccion));
var txtPuntos = ui.Textbox({placeholder: 'projects/mi-proyecto/assets/puntos_olofsson',
                            style: {width: '390px'}});
pnlConfig.add(txtPuntos);
pnlConfig.add(ui.Label('Avance guardado de una sesión anterior (opcional). Si lo indica, ' +
                       'se recuperan las respuestas y la configuración:', sNota));
var txtProgreso = ui.Textbox({placeholder: 'projects/mi-proyecto/assets/Fase2_avance_...',
                              style: {width: '390px'}});
pnlConfig.add(txtProgreso);
var btnCargar = ui.Button({label: 'Cargar puntos', style: {stretch: 'horizontal'}});
var lblCarga = ui.Label('', sNota);
pnlConfig.add(btnCargar).add(lblCarga);

var pnlOpciones = ui.Panel([], null, {shown: false});
pnlConfig.add(pnlOpciones);

// 2. Tipo de mapa
pnlOpciones.add(ui.Label('2. Tipo de mapa', sSeccion));
var selTipo = ui.Select({
  items: [{label: 'Temático (una fecha)', value: 'tematico'},
          {label: 'De cambio (dos fechas)', value: 'cambio'}],
  value: 'tematico', style: {width: '240px'}});
pnlOpciones.add(selTipo);
pnlOpciones.add(ui.Label('Temático: el intérprete asigna la clase. De cambio: registra la ' +
                         'cobertura en cada fecha y la clase sale de la tabla de reglas.', sNota));

// 3. Leyenda
pnlOpciones.add(ui.Label('3. Leyenda de referencia', sSeccion));
pnlOpciones.add(ui.Label('Clases que puede asignar el intérprete. Se llenan con las clases del ' +
                         'mapa; puede corregir los nombres o agregar clases que el mapa no ' +
                         'tiene (por ejemplo, "Otro"). Use los mismos códigos del mapa.', sNota));
var pnlLeyenda = ui.Panel();
var filasLeyenda = [];
var btnAgregarClase = ui.Button({label: '+ Agregar clase'});
pnlOpciones.add(pnlLeyenda).add(btnAgregarClase);

// 4. Cambio: coberturas y reglas
var pnlCambio = ui.Panel([], null, {shown: false});
pnlCambio.add(ui.Label('4. Coberturas y reglas de cambio', sSeccion));
pnlCambio.add(ui.Label('Coberturas que se registran en cada fecha, separadas por comas. ' +
                       '"No interpretable" se agrega sola.', sNota));
var txtCob = ui.Textbox({value: 'Manglar, No manglar', style: {width: '390px'}});
var btnReglas = ui.Button({label: 'Generar tabla de reglas', style: {stretch: 'horizontal'}});
var pnlReglas = ui.Panel();
var selReglas = {};       // 'ci|cf' -> ui.Select
pnlCambio.add(txtCob).add(btnReglas).add(pnlReglas);
pnlOpciones.add(pnlCambio);

// 5. Imágenes y unidad
pnlOpciones.add(ui.Label('5. Imágenes y unidad de evaluación', sSeccion));
var txtAnioIni = ui.Textbox({value: '2015', style: {width: '70px'}});
var txtAnioFin = ui.Textbox({value: '2023', style: {width: '70px'}});
var txtVentana = ui.Textbox({value: '1', style: {width: '70px'}});
var txtLado = ui.Textbox({value: '30', style: {width: '70px'}});
var chkNicfi = ui.Checkbox({label: 'Usar Planet NICFI (requiere acceso)', value: false});
var filaAnioIni = fila([etiqueta('Año inicial:', '170px'), txtAnioIni]);
var lblAnioFin = etiqueta('Año del mapa:', '170px');
pnlOpciones.add(filaAnioIni);
pnlOpciones.add(fila([lblAnioFin, txtAnioFin]));
pnlOpciones.add(fila([etiqueta('Años ± del compuesto Landsat:', '170px'), txtVentana]));
pnlOpciones.add(fila([etiqueta('Lado de la unidad (m):', '170px'), txtLado]));
pnlOpciones.add(chkNicfi);

// 6. Intérprete y salida
pnlOpciones.add(ui.Label('6. Intérprete y carpeta de salida', sSeccion));
var txtInterprete = ui.Textbox({placeholder: 'Nombre del intérprete', style: {width: '250px'}});
var txtCarpeta = ui.Textbox({placeholder: 'projects/mi-proyecto/assets', style: {width: '390px'}});
pnlOpciones.add(fila([etiqueta('Intérprete:'), txtInterprete]));
pnlOpciones.add(ui.Label('Carpeta de assets donde se exporta el avance:', sNota));
pnlOpciones.add(txtCarpeta);

var btnIniciar = ui.Button({label: '▶ Iniciar interpretación',
                            style: {stretch: 'horizontal', fontWeight: 'bold'}});
var lblErrConfig = ui.Label('', sError);
pnlOpciones.add(btnIniciar).add(lblErrConfig);


// ---------- Leyenda y reglas ----------
function agregarFilaLeyenda(codigo, nombre) {
  var txtC = ui.Textbox({value: codigo === undefined ? '' : String(codigo), style: {width: '60px'}});
  var txtN = ui.Textbox({value: nombre || '', placeholder: 'Nombre', style: {width: '230px'}});
  var f = {cod: txtC, nom: txtN};
  var btnQuitar = ui.Button({label: '✕', style: {padding: '0'}});
  var p = fila([txtC, txtN, btnQuitar]);
  btnQuitar.onClick(function () {
    pnlLeyenda.remove(p);
    filasLeyenda.splice(filasLeyenda.indexOf(f), 1);
  });
  filasLeyenda.push(f);
  pnlLeyenda.add(p);
}

function leerLeyenda() {
  var ley = {}, errores = [];
  filasLeyenda.forEach(function (f) {
    var c = String(f.cod.getValue() || '').trim(), n = String(f.nom.getValue() || '').trim();
    if (c === '' && n === '') return;
    if (c === '' || isNaN(Number(c)) || Math.round(Number(c)) !== Number(c)) {
      errores.push('Código no válido en la leyenda: "' + c + '"');
      return;
    }
    if (ley[String(Number(c))] !== undefined) errores.push('Código repetido en la leyenda: ' + c);
    ley[String(Number(c))] = n || ('Clase_' + c);
  });
  return {leyenda: ley, errores: errores};
}

function leerCoberturas() {
  var vistas = {};
  return String(txtCob.getValue() || '').split(',').map(function (t) { return t.trim(); })
    .filter(function (t) {
      if (t === '' || t === NO_INTERP || vistas[t]) return false;
      vistas[t] = true;
      return true;
    });
}

function generarReglas(previas) {
  var antes = previas || {};
  Object.keys(selReglas).forEach(function (k) {
    if (antes[k] === undefined && selReglas[k].getValue()) antes[k] = selReglas[k].getValue();
  });
  var ley = leerLeyenda().leyenda;
  var items = Object.keys(ley).sort(function (a, b) { return Number(a) - Number(b); })
    .map(function (c) { return {label: c + ' · ' + ley[c], value: c}; });
  var cobs = leerCoberturas();
  pnlReglas.clear();
  selReglas = {};
  if (cobs.length < 2) {
    pnlReglas.add(ui.Label('Escriba al menos dos coberturas.', sError));
    return;
  }
  pnlReglas.add(fila([ui.Label('Inicial → final', {width: '170px', fontWeight: 'bold'}),
                      ui.Label('Clase de referencia', {fontWeight: 'bold'})]));
  cobs.forEach(function (ci) {
    cobs.forEach(function (cf) {
      var k = ci + '|' + cf;
      var valor = antes[k] !== undefined && ley[String(antes[k])] !== undefined ? String(antes[k]) : null;
      var s = ui.Select({items: items, value: valor, placeholder: 'Clase...', style: {width: '200px'}});
      selReglas[k] = s;
      pnlReglas.add(fila([ui.Label(ci + ' → ' + cf, {width: '170px'}), s]));
    });
  });
}

function refrescarTipo() {
  var cambio = selTipo.getValue() === 'cambio';
  mostrarPanel(pnlCambio, cambio);
  mostrarPanel(filaAnioIni, cambio);
  lblAnioFin.setValue(cambio ? 'Año final:' : 'Año del mapa:');
  if (cambio && Object.keys(selReglas).length === 0) generarReglas();
}

selTipo.onChange(refrescarTipo);
btnAgregarClase.onClick(function () { agregarFilaLeyenda('', ''); });
btnReglas.onClick(function () { generarReglas(); });


// ---------- Carga de puntos (y del avance) ----------
function aplicarConfig(c) {
  if (c.leyenda) {
    pnlLeyenda.clear();
    filasLeyenda = [];
    Object.keys(c.leyenda).sort(function (a, b) { return Number(a) - Number(b); })
      .forEach(function (k) { agregarFilaLeyenda(k, c.leyenda[k]); });
  }
  if (c.coberturas) txtCob.setValue(c.coberturas.join(', '), false);
  if (c.anioIni !== undefined) txtAnioIni.setValue(String(c.anioIni), false);
  if (c.anioFin !== undefined) txtAnioFin.setValue(String(c.anioFin), false);
  if (c.ventana !== undefined) txtVentana.setValue(String(c.ventana), false);
  if (c.lado !== undefined) txtLado.setValue(String(c.lado), false);
  if (c.nicfi !== undefined) chkNicfi.setValue(c.nicfi, false);
  if (c.interprete) txtInterprete.setValue(c.interprete, false);
  if (c.carpeta) txtCarpeta.setValue(c.carpeta, false);
  if (c.tipo) selTipo.setValue(c.tipo, false);
  var previas = {};
  (c.reglas || []).forEach(function (r) { previas[r[0] + '|' + r[1]] = String(r[2]); });
  selReglas = {};
  if (c.tipo === 'cambio') generarReglas(previas);
  refrescarTipo();
}

function cargar() {
  var asset = String(txtPuntos.getValue() || '').trim();
  if (!asset) { lblCarga.setValue('Escriba la ruta del asset de puntos.'); return; }
  lblCarga.setValue('Cargando puntos...');
  mostrarPanel(pnlOpciones, false);
  ee.FeatureCollection(asset).evaluate(function (fc, err) {
    if (err) { lblCarga.setValue('No se pudo leer el asset: ' + err); return; }
    if (!fc.features.length) { lblCarga.setValue('El asset no tiene puntos.'); return; }
    var p0 = fc.features[0].properties;
    campoId = primerCampo(p0, CAMPOS_ID);
    campoMapa = primerCampo(p0, CAMPOS_MAPA);
    var campoNom = primerCampo(p0, CAMPOS_NOMBRE);
    if (!campoMapa) {
      lblCarga.setValue('No se encontró el campo de clase del mapa (' + CAMPOS_MAPA.join(' o ') +
                        '). ¿Son los puntos de la Fase 1?');
      return;
    }
    var ley = {};
    puntos = fc.features.map(function (f) {
      var pr = f.properties;
      var clase = Number(pr[campoMapa]);
      if (ley[String(clase)] === undefined) ley[String(clase)] = campoNom ? String(pr[campoNom]) : '';
      return {pid: String(campoId ? pr[campoId] : f.id), lon: f.geometry.coordinates[0],
              lat: f.geometry.coordinates[1], props: pr};
    });
    resp = {};
    var base = asset.substring(0, asset.lastIndexOf('/'));
    var cfgInicial = {leyenda: ley, carpeta: base, tipo: selTipo.getValue()};
    var txt = puntos.length + ' puntos · campo de clase del mapa: ' + campoMapa +
              ' · ' + Object.keys(ley).length + ' clases.';

    var prog = String(txtProgreso.getValue() || '').trim();
    if (!prog) {
      aplicarConfig(cfgInicial);
      lblCarga.setValue(txt);
      mostrarPanel(pnlOpciones, true);
      return;
    }
    ee.FeatureCollection(prog).evaluate(function (pf, err2) {
      if (err2) {
        aplicarConfig(cfgInicial);
        lblCarga.setValue(txt + ' No se pudo leer el avance: ' + err2);
        mostrarPanel(pnlOpciones, true);
        return;
      }
      var cfgPrevia = null, n = 0;
      pf.features.forEach(function (f) {
        var pr = f.properties;
        if (!cfgPrevia && pr.CONFIG_JSON) {
          try { cfgPrevia = JSON.parse(pr.CONFIG_JSON); } catch (e) { cfgPrevia = null; }
        }
        var id = primerCampo(pr, CAMPOS_ID);
        var c = Number(pr.CLASE_REF);
        if (!id || isNaN(c) || c === -99) return;
        resp[String(pr[id])] = {ci: pr.COB_INICIAL || '', cf: pr.COB_FINAL || '', clase: c,
          conf: pr.CONFIANZA || '', obs: pr.OBS || '', fecha: pr.FECHA_INTERP || ''};
        n++;
      });
      aplicarConfig(cfgPrevia || cfgInicial);
      lblCarga.setValue(txt + ' Avance recuperado: ' + n + ' puntos interpretados' +
                        (cfgPrevia ? ' y la configuración anterior.' : ' (sin configuración guardada).'));
      mostrarPanel(pnlOpciones, true);
    });
  });
}
btnCargar.onClick(cargar);


// ---------- Validar configuración e iniciar ----------
function leerConfig() {
  var errores = [];
  var L = leerLeyenda();
  errores = errores.concat(L.errores);
  if (Object.keys(L.leyenda).length === 0) errores.push('La leyenda está vacía.');
  var cfg = {tipo: selTipo.getValue(), leyenda: L.leyenda, coberturas: [], reglas: [],
             anioIni: Number(txtAnioIni.getValue()), anioFin: Number(txtAnioFin.getValue()),
             ventana: Number(txtVentana.getValue()), lado: Number(txtLado.getValue()),
             nicfi: chkNicfi.getValue(), interprete: String(txtInterprete.getValue() || ''),
             carpeta: String(txtCarpeta.getValue() || '').trim(),
             asset: String(txtPuntos.getValue() || '').trim(), semilla: SEMILLA_ORDEN};
  function anio(v, nombre) {
    if (!(v >= 1984 && v <= 2100 && Math.round(v) === v)) errores.push(nombre + ' no es un año válido.');
  }
  anio(cfg.anioFin, cfg.tipo === 'cambio' ? 'El año final' : 'El año del mapa');
  if (!(cfg.ventana >= 0 && cfg.ventana <= 5)) errores.push('Los años ± del compuesto deben estar entre 0 y 5.');
  if (!(cfg.lado > 0)) errores.push('El lado de la unidad debe ser mayor que 0.');
  if (cfg.tipo === 'cambio') {
    anio(cfg.anioIni, 'El año inicial');
    if (cfg.anioIni >= cfg.anioFin) errores.push('El año inicial debe ser anterior al final.');
    cfg.coberturas = leerCoberturas();
    if (cfg.coberturas.length < 2) errores.push('Escriba al menos dos coberturas.');
    if (Object.keys(selReglas).length === 0) errores.push('Genere la tabla de reglas.');
    var faltan = [];
    cfg.coberturas.forEach(function (ci) {
      cfg.coberturas.forEach(function (cf) {
        var s = selReglas[ci + '|' + cf];
        if (!s) { faltan.push(ci + ' → ' + cf); return; }
        var v = s.getValue();
        if (v === null || v === undefined || v === '') faltan.push(ci + ' → ' + cf);
        else cfg.reglas.push([ci, cf, Number(v)]);
      });
    });
    if (faltan.length && Object.keys(selReglas).length) {
      errores.push('Falta la clase de referencia en las reglas: ' + faltan.join('; ') +
                   '. Si cambió las coberturas, pulse "Generar tabla de reglas".');
    }
  }
  return {cfg: cfg, errores: errores};
}

btnIniciar.onClick(function () {
  var r = leerConfig();
  if (r.errores.length) { lblErrConfig.setValue(r.errores.join('\n')); return; }
  lblErrConfig.setValue('');
  CFG = r.cfg;
  orden = ordenCiego(puntos, CFG.semilla);
  construirInterp();
  mostrarPanel(pnlConfig, false);
  mostrarPanel(pnlInterp, true);
  var primero = 0;
  for (var k = 0; k < orden.length; k++) { if (!resp[orden[k].pid]) { primero = k; break; } }
  mostrar(primero);
});


// =============================================================================
// 7. PANTALLA DE INTERPRETACIÓN
// =============================================================================
var w = {};   // widgets de la pantalla de interpretación

function construirInterp() {
  pnlInterp.clear();
  var cambio = CFG.tipo === 'cambio';
  pnlInterp.add(ui.Label('El avance se pierde si recarga la página: expórtelo o descárguelo ' +
                         'con frecuencia.', sError));
  w.progreso = ui.Label('', sOk);
  w.punto = ui.Label('', {fontWeight: 'bold', fontSize: '16px', margin: '4px 8px'});
  w.coord = ui.Label('', sNota);
  pnlInterp.add(w.progreso).add(w.punto).add(w.coord);

  pnlInterp.add(ui.Label('Imágenes', sSeccion));
  if (cambio) {
    pnlInterp.add(fila([
      ui.Button({label: 'Ver fecha inicial (' + CFG.anioIni + ')', onClick: function () { verFecha('T1'); }}),
      ui.Button({label: 'Ver fecha final (' + CFG.anioFin + ')', onClick: function () { verFecha('T2'); }})]));
  }
  pnlInterp.add(ui.Label('Las demás capas (falso color, Sentinel-2, NICFI) se activan en el panel ' +
                         'de capas. El fondo satelital de Google no tiene fecha conocida: úselo ' +
                         'solo como apoyo.', sNota));

  pnlInterp.add(ui.Label('Interpretación', sSeccion));
  var opcCob = CFG.coberturas.concat([NO_INTERP]);
  var opcClase = Object.keys(CFG.leyenda).sort(function (a, b) { return Number(a) - Number(b); })
    .map(function (c) { return {label: c + ' · ' + CFG.leyenda[c], value: c}; })
    .concat([{label: NO_INTERP, value: NO_INTERP}]);
  w.clase = ui.Label('Clase de referencia: —', {margin: '4px 8px'});
  w.ini = ui.Select({items: opcCob, placeholder: 'Cobertura en ' + CFG.anioIni, onChange: actualizarClase});
  w.fin = ui.Select({items: opcCob, placeholder: 'Cobertura en ' + CFG.anioFin, onChange: actualizarClase});
  w.cls = ui.Select({items: opcClase, placeholder: 'Clase de referencia', onChange: actualizarClase});
  w.conf = ui.Select({items: CONFIANZAS, placeholder: 'Confianza'});
  w.obs = ui.Textbox({placeholder: 'Observaciones', style: {width: '390px'}});
  if (cambio) {
    pnlInterp.add(fila([etiqueta('Cobertura en ' + CFG.anioIni + ':', '150px'), w.ini]));
    pnlInterp.add(fila([etiqueta('Cobertura en ' + CFG.anioFin + ':', '150px'), w.fin]));
    pnlInterp.add(w.clase);
  } else {
    pnlInterp.add(fila([etiqueta('Clase en ' + CFG.anioFin + ':', '150px'), w.cls]));
  }
  pnlInterp.add(fila([etiqueta('Confianza:', '150px'), w.conf]));
  pnlInterp.add(w.obs);

  w.estado = ui.Label('', sError);
  w.pendientes = ui.Checkbox({label: 'Saltar a puntos sin interpretar', value: true});
  pnlInterp.add(ui.Button({label: 'Guardar y siguiente ▶', style: {stretch: 'horizontal', fontWeight: 'bold'},
    onClick: function () { if (guardar()) siguiente(w.pendientes.getValue()); }}));
  pnlInterp.add(fila([
    ui.Button({label: '◀ Anterior', onClick: function () { mostrar((actual - 1 + orden.length) % orden.length); }}),
    ui.Button({label: 'Saltar', onClick: function () { siguiente(w.pendientes.getValue()); }})]));
  pnlInterp.add(w.pendientes).add(w.estado);
  w.ir = ui.Textbox({placeholder: 'ID ciego', style: {width: '90px'}});
  pnlInterp.add(fila([w.ir, ui.Button({label: 'Ir', onClick: function () {
    var k = parseInt(w.ir.getValue(), 10);
    if (k >= 1 && k <= orden.length) mostrar(k - 1);
    else w.estado.setValue('ID fuera de rango (1 a ' + orden.length + ').');
  }})]));

  pnlInterp.add(ui.Label('Guardar avance', sSeccion));
  w.link = ui.Label('', sNota);
  w.msg = ui.Label('', sNota);
  pnlInterp.add(ui.Button({label: 'Descargar CSV del avance', style: {stretch: 'horizontal'}, onClick: descargarCSV}));
  pnlInterp.add(w.link);
  pnlInterp.add(ui.Button({label: 'Exportar avance a asset y Drive (Tasks)', style: {stretch: 'horizontal'},
                           onClick: exportarAvance}));
  pnlInterp.add(w.msg);
  pnlInterp.add(ui.Button({label: '⚙ Volver a la configuración', style: {stretch: 'horizontal'},
    onClick: function () { mostrarPanel(pnlInterp, false); mostrarPanel(pnlConfig, true); }}));
}

function actualizarClase() {
  var c = claseReferencia(CFG, w.ini.getValue(), w.fin.getValue(), w.cls.getValue());
  w.clase.setValue('Clase de referencia: ' + (c === null ? '—' :
                   c === undefined ? 'no hay regla para esta combinación' :
                   c + ' · ' + nombreClase(CFG, c)));
}

function actualizarProgreso() {
  var hechos = Object.keys(resp).filter(function (k) { return orden.some(function (p) { return p.pid === k; }); }).length;
  w.progreso.setValue('Interpretados: ' + hechos + ' de ' + orden.length +
                      (hechos === orden.length ? ' · ¡Completo! Exporte el resultado.' : ''));
}

function dibujar(p) {
  var visibles = {};
  Map.layers().forEach(function (l) { visibles[l.getName()] = l.getShown(); });
  Map.layers().reset();
  capas = [];
  var pt = ee.Geometry.Point([p.lon, p.lat]);
  var zona = pt.buffer(3000);
  function agregar(img, vis, nombre, fecha, porDefecto) {
    var l = ui.Map.Layer(img, vis, nombre, nombre in visibles ? visibles[nombre] : porDefecto);
    Map.layers().add(l);
    capas.push({layer: l, fecha: fecha, natural: vis === VIS_L_NAT});
  }
  if (CFG.tipo === 'cambio') {
    var l1 = landsat(CFG.anioIni, CFG.ventana, zona);
    agregar(l1, VIS_L_NAT, 'Landsat ' + CFG.anioIni + ' color natural', 'T1', false);
    agregar(l1, VIS_L_FAL, 'Landsat ' + CFG.anioIni + ' falso color (SWIR-NIR-R)', 'T1', false);
    if (CFG.anioIni >= ANIO_MIN_S2) {
      agregar(sentinel2(CFG.anioIni, zona), VIS_S_NAT, 'Sentinel-2 ' + CFG.anioIni + ' color natural', 'T1', false);
    }
  }
  var l2 = landsat(CFG.anioFin, CFG.ventana, zona);
  agregar(l2, VIS_L_NAT, 'Landsat ' + CFG.anioFin + ' color natural', 'T2', true);
  agregar(l2, VIS_L_FAL, 'Landsat ' + CFG.anioFin + ' falso color (SWIR-NIR-R)', 'T2', false);
  if (CFG.anioFin >= ANIO_MIN_S2) {
    var s2 = sentinel2(CFG.anioFin, zona);
    agregar(s2, VIS_S_NAT, 'Sentinel-2 ' + CFG.anioFin + ' color natural', 'T2', false);
    agregar(s2, VIS_S_FAL, 'Sentinel-2 ' + CFG.anioFin + ' falso color', 'T2', false);
  }
  if (CFG.nicfi && CFG.anioFin >= 2016) {
    agregar(nicfi(CFG.anioFin, zona), VIS_NICFI, 'Planet NICFI ' + CFG.anioFin, 'T2', false);
  }
  var cuadro = ee.FeatureCollection([ee.Feature(pt.buffer(CFG.lado / 2).bounds())])
    .style({color: 'FFFF00', fillColor: '00000000', width: 2});
  Map.layers().add(ui.Map.Layer(cuadro, {}, 'Unidad de evaluación (' + CFG.lado + ' m)', true));
  Map.centerObject(pt, ZOOM);
}

function verFecha(fecha) {
  capas.forEach(function (c) { c.layer.setShown(c.fecha === fecha && c.natural); });
}

function mostrar(i) {
  actual = i;
  var p = orden[i];
  w.estado.setValue('');
  w.punto.setValue('Punto ' + p.idc + ' de ' + orden.length);
  w.coord.setValue('Lon ' + p.lon.toFixed(6) + ' · Lat ' + p.lat.toFixed(6));
  var r = resp[p.pid];
  w.ini.setValue(r && r.ci ? r.ci : null, false);
  w.fin.setValue(r && r.cf ? r.cf : null, false);
  w.cls.setValue(r && CFG.tipo !== 'cambio' ? (r.clase === -1 ? NO_INTERP : String(r.clase)) : null, false);
  w.conf.setValue(r && r.conf ? r.conf : null, false);
  w.obs.setValue(r ? r.obs : '', false);
  actualizarClase();
  actualizarProgreso();
  dibujar(p);
}

function guardar() {
  var cambio = CFG.tipo === 'cambio';
  var ci = cambio ? w.ini.getValue() : '', cf = cambio ? w.fin.getValue() : '';
  var clase = claseReferencia(CFG, ci, cf, w.cls.getValue());
  if (clase === null) {
    w.estado.setValue(cambio ? 'Seleccione la cobertura de las dos fechas antes de guardar.'
                             : 'Seleccione la clase de referencia antes de guardar.');
    return false;
  }
  if (clase === undefined) {
    w.estado.setValue('No hay regla para esa combinación de coberturas.');
    return false;
  }
  resp[orden[actual].pid] = {ci: ci || '', cf: cf || '', clase: clase,
    conf: w.conf.getValue() || '', obs: w.obs.getValue() || '', fecha: new Date().toISOString()};
  actualizarProgreso();
  return true;
}

function siguiente(soloPendientes) {
  for (var k = 1; k <= orden.length; k++) {
    var j = (actual + k) % orden.length;
    if (!soloPendientes || !resp[orden[j].pid]) { mostrar(j); return; }
  }
  w.estado.setValue('Todos los puntos están interpretados. Exporte el resultado.');
}


// =============================================================================
// 8. SALIDAS
// =============================================================================
function sello() {
  var d = new Date();
  function dd(x) { return (x < 10 ? '0' : '') + x; }
  return d.getFullYear() + dd(d.getMonth() + 1) + dd(d.getDate()) + '_' + dd(d.getHours()) + dd(d.getMinutes());
}

function columnas() {
  var originales = Object.keys(orden.length ? orden[0].props : {})
    .filter(function (k) { return CAMPOS_NUEVOS.indexOf(k) < 0 && k !== 'CLASE_REF'; });
  return ['ID_CIEGO'].concat(originales).concat(CAMPOS_NUEVOS.slice(1));
}

function construirSalida() {
  var cfgTxt = JSON.stringify(CFG);
  var feats = orden.map(function (p) {
    var r = resp[p.pid];
    var props = {};
    Object.keys(p.props).forEach(function (k) { props[k] = p.props[k]; });
    props.ID_CIEGO = p.idc;
    props.COB_INICIAL = r ? r.ci : '';
    props.COB_FINAL = r ? r.cf : '';
    props.CLASE_REF = r ? r.clase : -99;               // -99 = sin interpretar
    props.NOMBRE_REF = r ? nombreClase(CFG, r.clase) : 'Sin_interpretar';
    props.CONFIANZA = r ? r.conf : '';
    props.OBS = r ? r.obs : '';
    props.INTERPRETE = CFG.interprete;
    props.FECHA_INTERP = r ? r.fecha : '';
    props.CONFIG_JSON = cfgTxt;
    if ('Ref_Verdad_Terreno' in props) props.Ref_Verdad_Terreno = props.NOMBRE_REF;
    return ee.Feature(ee.Geometry.Point([p.lon, p.lat]), props);
  });
  return ee.FeatureCollection(feats);
}

function descargarCSV() {
  w.link.setValue('Preparando enlace...');
  construirSalida().getDownloadURL('csv', columnas(), 'Fase2_interpretacion_' + sello(), function (url, err) {
    if (err) { w.link.setValue('Error: ' + err); return; }
    w.link.setValue('⬇ Descargar CSV (' + Object.keys(resp).length + ' interpretados)');
    w.link.setUrl(url);
  });
}

function exportarAvance() {
  if (!CFG.carpeta) { w.msg.setValue('Indique la carpeta de assets en la configuración.'); return; }
  var s = sello(), salida = construirSalida();
  var destino = CFG.carpeta + '/Fase2_avance_' + s;
  try {
    Export.table.toAsset({collection: salida, description: 'Fase2_avance_' + s, assetId: destino});
    Export.table.toDrive({collection: salida, description: 'Fase2_avance_' + s + '_csv',
                          fileFormat: 'CSV', selectors: columnas()});
    w.msg.setValue('Se crearon dos tareas: ábralas en la pestaña "Tasks" y pulse "Run". ' +
                   'Para continuar otro día, escriba en "Avance guardado": ' + destino);
  } catch (e) {
    w.msg.setValue('No se pudo exportar (en una app publicada no se permite): use la descarga CSV.');
  }
}