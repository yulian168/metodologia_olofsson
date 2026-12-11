# -*- coding: utf-8 -*-
"""
MuestreoOlofsson.pyt
=====================
Caja de herramientas de Python para ArcGIS Pro (3.x).

Herramientas:
  - Fase 1: diseño de muestreo aleatorio estratificado
  - Fase 2: preparar interpretación (diseño de respuesta)
  - Fase 3: estimación de áreas y exactitud (análisis)

FASE 1 de la metodología de Olofsson et al. (2014):
"Good practices for estimating area and assessing accuracy of land change",
Remote Sensing of Environment 148: 42-57.

Diseño de muestreo aleatorio estratificado, donde los estratos son las
clases del mapa:

  1. Área por estrato (clase del mapa) y peso  Wh = Ah / A_total
  2. Desviación estándar esperada por estrato  Sh = sqrt(Uh * (1 - Uh)),
     con Uh = exactitud de usuario esperada (conjeturada) de la clase h
  3. Tamaño total de muestra (ec. 13 de Olofsson et al. 2014):
         n = ( Σ Wh·Sh / S(Ô) )²
     y, si se conoce el número de unidades N (píxeles), la versión completa:
         n = (Σ Wh·Sh)² / ( S(Ô)² + (1/N) Σ Wh·Sh² )
     donde S(Ô) es el error estándar objetivo de la exactitud global.
  4. Asignación de n entre estratos. Por defecto, la recomendada por
     Olofsson: un mínimo por estrato (50–100) para las clases raras y el
     resto proporcional al área.
  5. Selección aleatoria de las unidades de muestra (píxeles o puntos)
     dentro de cada estrato. Si se deja vacía la distancia mínima, es un
     muestreo aleatorio simple por estrato (Olofsson et al. 2014). Si se
     indica una distancia mínima (m), los puntos se sortean en orden
     aleatorio y se descarta todo candidato que quede a menos de esa
     distancia de un punto ya aceptado (inhibición secuencial simple).

Entradas aceptadas:
  - Ráster temático de enteros, de una banda, en sistema proyectado
    (no necesita Spatial Analyst).
  - Capa de polígonos con un campo de clase.

Salidas:
  - Clase de entidad de puntos con: ID_PUNTO, CLASE_MAPA, PESO_WH, AREA_HA,
    NH, X, Y y los campos vacíos CLASE_REF y OBS para la fase 2
    (interpretación de referencia).
  - CSV opcional con la tabla de diseño (Wh, Ui, Sh, nh, errores esperados).
"""

import arcpy
import csv
import json
import math
import numpy as np

METODOS = [
    "Mínimo por estrato + proporcional (Olofsson et al. 2014)",
    "Proporcional al área",
    "Igual por estrato",
    "Neyman (óptima para la exactitud global)",
]

TAM_BLOQUE = 4096  # filas/columnas por bloque al leer rásteres grandes
# Candidatos por punto pedido cuando hay distancia mínima (se amplía si faltan)
FACTORES_CANDIDATOS = (5, 20, 100, 400)


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _ruta(valor):
    """Devuelve la ruta en disco de una capa o dataset."""
    try:
        return arcpy.Describe(valor).catalogPath
    except Exception:
        return str(valor)


def _es_raster(valor):
    try:
        d = arcpy.Describe(valor)
    except Exception:
        return False
    if getattr(d, "dataType", "") in ("RasterLayer", "RasterDataset", "RasterBand",
                                      "MosaicLayer", "MosaicDataset"):
        return True
    return getattr(d, "datasetType", "") == "RasterDataset"


def _clave_orden(c):
    try:
        return (0, float(c), "")
    except (TypeError, ValueError):
        return (1, 0.0, str(c))


def _etiqueta(v):
    """Etiqueta de texto uniforme para una clase."""
    if isinstance(v, float) and v.is_integer():
        v = int(v)
    return str(v).strip()


def _clases_rapidas(capa, campo, raster, excluir=None):
    """Lista de clases para precargar la tabla de exactitudes esperadas.

    Ráster: primero intenta leer la tabla de atributos (campo Value). Si el
    ráster no tiene tabla de atributos, lee los valores directamente de los
    píxeles (por bloques), igual que al ejecutar la herramienta.
    Polígonos: lee los valores distintos del campo de clase.
    Las clases indicadas en 'excluir' no se incluyen."""
    excluir = excluir or set()
    clases = set()
    if raster:
        try:
            with arcpy.da.SearchCursor(_ruta(capa), ["Value"]) as cur:
                for (v,) in cur:
                    clases.add(_etiqueta(v))
        except Exception:
            clases = set()
        if not clases:
            # Sin tabla de atributos: se leen los píxeles
            try:
                ras = arcpy.Raster(_ruta(capa))
                for v in _conteo_raster(ras):
                    clases.add(_etiqueta(v))
            except Exception:
                return []
    elif campo:
        try:
            with arcpy.da.SearchCursor(capa, [campo]) as cur:
                for (v,) in cur:
                    if v is not None:
                        clases.add(_etiqueta(v))
        except Exception:
            return []
    clases = {c for c in clases if c not in excluir}
    return sorted(clases, key=_clave_orden)


def _lista_excluir(texto):
    """Convierte '0, 255' en {'0', '255'}."""
    return {_etiqueta(e.strip()) for e in (texto or "").split(",") if e.strip()}


def _redondear(objetivos):
    """Redondeo por mayor residuo: conserva la suma total."""
    total = int(round(sum(objetivos.values())))
    base = {k: int(math.floor(v)) for k, v in objetivos.items()}
    faltan = total - sum(base.values())
    restos = sorted(objetivos, key=lambda k: objetivos[k] - base[k], reverse=True)
    for k in restos[:max(faltan, 0)]:
        base[k] += 1
    return base


def _asignar(metodo, n, W, S, n_min):
    """Asigna el tamaño total n entre estratos. Devuelve dict clase -> nh."""
    clases = list(W.keys())
    K = len(clases)

    if metodo == METODOS[2]:  # igual
        return _redondear({c: n / K for c in clases})

    if metodo == METODOS[3]:  # Neyman
        suma = sum(W[c] * S[c] for c in clases)
        if suma <= 0:
            return _redondear({c: n * W[c] for c in clases})
        return _redondear({c: n * W[c] * S[c] / suma for c in clases})

    if metodo == METODOS[1]:  # proporcional
        return _redondear({c: n * W[c] for c in clases})

    # Mínimo por estrato + proporcional (recomendación de Olofsson)
    if n_min * K >= n:
        arcpy.AddWarning(
            "n = {} no alcanza para {} estratos con un mínimo de {}. "
            "Se asignan {} puntos a cada estrato (n total = {}).".format(
                n, K, n_min, n_min, n_min * K))
        return {c: n_min for c in clases}

    fijos = {}
    while True:
        libres = [c for c in clases if c not in fijos]
        n_rest = n - n_min * len(fijos)
        w_libres = sum(W[c] for c in libres)
        props = {c: n_rest * W[c] / w_libres for c in libres}
        nuevos = [c for c in libres if props[c] < n_min]
        if not nuevos:
            break
        for c in nuevos:
            fijos[c] = n_min
    asign = _redondear(props)
    asign.update(fijos)
    return asign


# ---------------------------------------------------------------------------
# Lectura de rásteres por bloques (no carga todo el ráster en memoria)
# ---------------------------------------------------------------------------
def _bloques(ras):
    ext = ras.extent
    cw, ch = ras.meanCellWidth, ras.meanCellHeight
    nd = ras.noDataValue
    for r0 in range(0, ras.height, TAM_BLOQUE):
        nr = min(TAM_BLOQUE, ras.height - r0)
        for c0 in range(0, ras.width, TAM_BLOQUE):
            nc = min(TAM_BLOQUE, ras.width - c0)
            # centro de la celda inferior izquierda del bloque
            ll = arcpy.Point(ext.XMin + (c0 + 0.5) * cw,
                             ext.YMax - (r0 + nr - 0.5) * ch)
            if nd is not None:
                arr = arcpy.RasterToNumPyArray(ras, ll, nc, nr, nodata_to_value=nd)
                valido = arr != nd
            else:
                arr = arcpy.RasterToNumPyArray(ras, ll, nc, nr)
                valido = np.ones(arr.shape, dtype=bool)
            yield r0, c0, arr, valido


def _conteo_raster(ras):
    conteo = {}
    for _, _, arr, valido in _bloques(ras):
        vals, cnts = np.unique(arr[valido], return_counts=True)
        for v, c in zip(vals.tolist(), cnts.tolist()):
            conteo[v] = conteo.get(v, 0) + int(c)
    return conteo


def _muestrear_raster(ras, asignacion, valores, conteo, rng):
    """Selección aleatoria simple de píxeles dentro de cada estrato.

    Para cada clase se sortean nh rangos sin reemplazo en [0, Nh) y luego
    se recorre el ráster una vez, ubicando el píxel que corresponde a cada
    rango. Devuelve una lista de (clase, x, y) en el centro del píxel."""
    ext = ras.extent
    cw, ch = ras.meanCellWidth, ras.meanCellHeight
    rangos, acum = {}, {}
    for clase, nh in asignacion.items():
        if nh > 0:
            v = valores[clase]
            rangos[clase] = np.sort(rng.choice(conteo[v], size=nh, replace=False))
            acum[clase] = 0
    puntos = []
    for r0, c0, arr, valido in _bloques(ras):
        nc = arr.shape[1]
        for clase, rk in rangos.items():
            pos = np.flatnonzero((arr == valores[clase]) & valido)
            c = pos.size
            if c == 0:
                continue
            ini = acum[clase]
            lo = np.searchsorted(rk, ini, side="left")
            hi = np.searchsorted(rk, ini + c, side="left")
            if hi > lo:
                sel = pos[rk[lo:hi] - ini]
                filas, cols = sel // nc, sel % nc
                xs = ext.XMin + (c0 + cols + 0.5) * cw
                ys = ext.YMax - (r0 + filas + 0.5) * ch
                puntos.extend((clase, float(x), float(y)) for x, y in zip(xs, ys))
            acum[clase] = ini + c
    return puntos


# ---------------------------------------------------------------------------
# Distancia mínima entre puntos (opcional)
# ---------------------------------------------------------------------------
def _distancia_m(valor):
    """Distancia mínima en metros; None si está vacía o es 0 (aleatorio puro)."""
    if valor in (None, ""):
        return None
    d = float(str(valor).replace(",", "."))
    return d if d > 0 else None


def _inhibicion(candidatos, asignacion, d, rng):
    """Selección aleatoria secuencial con distancia mínima.

    Los candidatos (clase, x, y), ya sorteados al azar dentro de cada estrato,
    se recorren en un orden aleatorio. Cada uno se acepta si su estrato aún
    no completa nh y no hay ningún punto aceptado (de cualquier estrato) a
    menos de d unidades del mapa. Devuelve (puntos, faltantes por clase)."""
    faltan = {c: n for c, n in asignacion.items() if n > 0}
    pendientes = sum(faltan.values())
    d2 = d * d * (1 - 1e-9)          # tolerancia numérica
    celdas = {}                      # rejilla de lado d para buscar vecinos
    puntos = []
    for i in rng.permutation(len(candidatos)):
        if pendientes == 0:
            break
        clase, x, y = candidatos[i]
        if faltan.get(clase, 0) <= 0:
            continue
        ix, iy = int(math.floor(x / d)), int(math.floor(y / d))
        cerca = any((px - x) ** 2 + (py - y) ** 2 < d2
                    for dx in (-1, 0, 1) for dy in (-1, 0, 1)
                    for px, py in celdas.get((ix + dx, iy + dy), ()))
        if cerca:
            continue
        celdas.setdefault((ix, iy), []).append((x, y))
        puntos.append((clase, x, y))
        faltan[clase] -= 1
        pendientes -= 1
    return puntos, {c: n for c, n in faltan.items() if n > 0}


def _muestrear_raster_dist(ras, asignacion, valores, conteo, d, rng):
    """Muestreo por estrato con distancia mínima d (unidades del mapa).

    Sortea varios píxeles candidatos por cada punto pedido y aplica la
    inhibición. Si algún estrato no se completa, repite con más candidatos."""
    mejor = ([], dict(asignacion))
    for factor in FACTORES_CANDIDATOS:
        cand_asig = {c: min(conteo[valores[c]], nh * factor)
                     for c, nh in asignacion.items() if nh > 0}
        cand = _muestrear_raster(ras, cand_asig, valores, conteo, rng)
        puntos, faltan = _inhibicion(cand, asignacion, d, rng)
        if len(puntos) > len(mejor[0]):
            mejor = (puntos, faltan)
        if not faltan:
            break
        if all(cand_asig[c] >= conteo[valores[c]] for c in cand_asig):
            break   # ya se usaron todos los píxeles de los estratos
    return mejor


# ---------------------------------------------------------------------------
# Caja de herramientas
# ---------------------------------------------------------------------------
# Colores de la simbología de la Fase 1 (se repiten si hay más de 10 clases)
PALETA_CLASES = [(27, 158, 119), (217, 95, 2), (117, 112, 179), (231, 41, 138),
                 (102, 166, 30), (230, 171, 2), (166, 118, 29), (31, 120, 180),
                 (102, 102, 102), (178, 223, 138)]


def _simbologia_por_clase(parametro, indice, clases, asign):
    """Asigna a la capa de salida una simbología de valores únicos por CLASE_MAPA.

    Usa un renderizador JSON (especificación Web Map) con SetParameterSymbology,
    de modo que no hace falta un archivo .lyrx junto a la caja de herramientas."""
    infos = []
    for k, c in enumerate(clases):
        r, g, b = PALETA_CLASES[k % len(PALETA_CLASES)]
        infos.append({
            "value": str(c),
            "label": "{} ({} puntos)".format(c, asign.get(c, 0)),
            "symbol": {"type": "esriSMS", "style": "esriSMSCircle",
                       "color": [r, g, b, 255], "size": 8, "angle": 0,
                       "xoffset": 0, "yoffset": 0,
                       "outline": {"type": "esriSLS", "style": "esriSLSSolid",
                                   "color": [255, 255, 255, 255], "width": 1}}})
    renderer = {"type": "uniqueValue", "field1": "CLASE_MAPA",
                "defaultSymbol": None, "defaultLabel": "", "uniqueValueInfos": infos}
    texto = "JSONRENDERER=" + json.dumps(renderer)
    try:
        arcpy.SetParameterSymbology(indice, texto)
    except Exception:
        try:
            parametro.symbology = texto
        except Exception:
            arcpy.AddWarning("No se pudo asignar la simbología por clase; "
                             "puede aplicarla en Simbología > Valores únicos > CLASE_MAPA.")
            return
    arcpy.AddMessage("Los puntos se muestran con un color por clase del mapa (campo CLASE_MAPA). "
                     "Apague esta capa durante la interpretación (Fase 2) para que sea ciega.")


class Toolbox(object):
    def __init__(self):
        self.label = "Muestreo Olofsson"
        self.alias = "olofsson"
        self.tools = [DisenoMuestreoEstratificado, PrepararInterpretacion,
                      EstimacionAreasExactitud]


class DisenoMuestreoEstratificado(object):
    def __init__(self):
        self.label = "Fase 1 - Diseño de muestreo aleatorio estratificado"
        self.description = (
            "Calcula pesos de estrato, tamaño de muestra y asignación según "
            "Olofsson et al. (2014) y genera los puntos de muestreo aleatorio "
            "estratificado a partir de un mapa clasificado.")
        self.canRunInBackground = False

    # ------------------------------------------------------------------
    def getParameterInfo(self):
        p0 = arcpy.Parameter(
            displayName="Mapa clasificado (ráster o polígonos)", name="mapa",
            datatype=["GPRasterLayer", "DERasterDataset", "GPFeatureLayer", "DEFeatureClass"],
            parameterType="Required", direction="Input")

        p1 = arcpy.Parameter(
            displayName="Campo de clase (solo polígonos)", name="campo_clase",
            datatype="Field", parameterType="Optional", direction="Input")
        p1.parameterDependencies = [p0.name]
        p1.filter.list = ["Short", "Long", "BigInteger", "Text", "Float", "Double"]

        p2 = arcpy.Parameter(
            displayName="Clases a excluir (separadas por coma, ej. 0, 255)",
            name="excluir", datatype="GPString",
            parameterType="Optional", direction="Input")

        p3 = arcpy.Parameter(
            displayName="Exactitud de usuario esperada por defecto (Ui)",
            name="ua_defecto", datatype="GPDouble",
            parameterType="Required", direction="Input")
        p3.value = 0.85

        p4 = arcpy.Parameter(
            displayName="Exactitud de usuario esperada por clase (Ui)",
            name="tabla_ua", datatype="GPValueTable",
            parameterType="Optional", direction="Input")
        p4.columns = [["GPString", "Clase"], ["GPDouble", "Ui esperada (0-1)"]]

        p5 = arcpy.Parameter(
            displayName="Error estándar objetivo de la exactitud global S(Ô)",
            name="se_objetivo", datatype="GPDouble",
            parameterType="Required", direction="Input")
        p5.value = 0.01

        p6 = arcpy.Parameter(
            displayName="Método de asignación", name="metodo",
            datatype="GPString", parameterType="Required", direction="Input")
        p6.filter.type = "ValueList"
        p6.filter.list = METODOS
        p6.value = METODOS[0]

        p7 = arcpy.Parameter(
            displayName="Mínimo de puntos por estrato", name="n_min",
            datatype="GPLong", parameterType="Optional", direction="Input")
        p7.value = 50

        p8 = arcpy.Parameter(
            displayName="Tamaño total de muestra fijo (opcional, reemplaza la fórmula)",
            name="n_fijo", datatype="GPLong",
            parameterType="Optional", direction="Input")

        p9 = arcpy.Parameter(
            displayName="Semilla aleatoria (reproducibilidad)", name="semilla",
            datatype="GPLong", parameterType="Required", direction="Input")
        p9.value = 12345

        p10 = arcpy.Parameter(
            displayName="Distancia mínima entre puntos, en metros (vacío = completamente aleatorio)",
            name="dist_min", datatype="GPDouble",
            parameterType="Optional", direction="Input")
        # Sin valor por defecto: muestreo aleatorio simple (Olofsson et al. 2014).
        # Para que traiga un valor, por ejemplo 90 m (3 píxeles de 30 m):
        # p10.value = 90

        p11 = arcpy.Parameter(
            displayName="Puntos de muestreo de salida", name="salida",
            datatype="DEFeatureClass", parameterType="Required", direction="Output")

        p12 = arcpy.Parameter(
            displayName="Tabla de diseño (CSV)", name="tabla_csv",
            datatype="DEFile", parameterType="Optional", direction="Output")
        p12.filter.list = ["csv"]

        return [p0, p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12]

    def isLicensed(self):
        return True

    # ------------------------------------------------------------------
    def updateParameters(self, p):
        if p[0].value:
            raster = _es_raster(p[0].value)
            p[1].enabled = not raster
            cambio_capa = ((p[0].altered and not p[0].hasBeenValidated) or
                           (p[1].altered and not p[1].hasBeenValidated))
            cambio_excl = p[2].altered and not p[2].hasBeenValidated
            excluir = _lista_excluir(p[2].valueAsText)
            ua = p[3].value if p[3].value else 0.85

            # Valores de Ui que el usuario ya escribió (se conservan)
            previos = {}
            for fila in (p[4].values or []):
                if fila and fila[0] not in (None, ""):
                    previos[_etiqueta(fila[0])] = fila[1]

            if cambio_capa or (cambio_excl and not previos):
                # Detecta las clases del mapa y llena la tabla de Ui
                campo = None if raster else p[1].valueAsText
                clases = _clases_rapidas(p[0].value, campo, raster, excluir)
                if clases:
                    p[4].values = [[c, previos.get(c, ua) if not cambio_capa else ua]
                                   for c in clases]
            elif cambio_excl:
                # Solo cambiaron las clases a excluir: se quitan de la tabla
                p[4].values = [[c, u] for c, u in previos.items() if c not in excluir]
        p[7].enabled = (p[6].valueAsText == METODOS[0])
        return

    def updateMessages(self, p):
        if p[0].value and not _es_raster(p[0].value) and not p[1].valueAsText:
            p[1].setErrorMessage("Para polígonos debe indicar el campo de clase.")
        if p[3].value is not None and not (0 < p[3].value < 1):
            p[3].setErrorMessage("La exactitud esperada debe estar entre 0 y 1.")
        if p[4].values:
            for fila in p[4].values:
                if fila[1] is None or not (0 < float(fila[1]) < 1):
                    p[4].setErrorMessage(
                        "Todas las exactitudes esperadas deben estar entre 0 y 1 "
                        "(revise la clase {}).".format(fila[0]))
                    break
        if p[5].value is not None and not (0 < p[5].value < 0.5):
            p[5].setErrorMessage("S(Ô) debe ser mayor que 0 (típico: 0.01–0.02).")
        if p[7].enabled and p[7].value is not None and p[7].value < 2:
            p[7].setErrorMessage("El mínimo por estrato debe ser al menos 2.")
        if p[8].value is not None and p[8].value < 2:
            p[8].setErrorMessage("El tamaño fijo debe ser al menos 2.")
        if p[10].value is not None:
            if p[10].value < 0:
                p[10].setErrorMessage("La distancia mínima no puede ser negativa.")
            elif p[10].value > 0:
                p[10].setWarningMessage(
                    "Los puntos siguen siendo aleatorios, pero ninguno quedará a menos "
                    "de {:g} m de otro. Esto se aparta del muestreo aleatorio simple: "
                    "repórtelo en el informe. Déjelo vacío para un muestreo "
                    "completamente aleatorio.".format(p[10].value))
        return

    # ------------------------------------------------------------------
    def execute(self, p, messages):
        arcpy.env.overwriteOutput = True

        capa = p[0].value
        campo = p[1].valueAsText
        excluir = {e.strip() for e in (p[2].valueAsText or "").split(",") if e.strip()}
        ua_def = float(p[3].value)
        tabla_ua = {_etiqueta(f[0]): float(f[1]) for f in (p[4].values or []) if f[1] is not None}
        se_obj = float(p[5].value)
        metodo = p[6].valueAsText
        n_min = int(p[7].value) if p[7].value else 50
        n_fijo = int(p[8].value) if p[8].value else None
        semilla = int(p[9].value)
        dist_m = _distancia_m(p[10].value)
        salida = p[11].valueAsText
        csv_out = p[12].valueAsText

        rng = np.random.default_rng(semilla)
        raster = _es_raster(capa)

        # ---------------- 1. Áreas por estrato ----------------
        arcpy.SetProgressorLabel("Calculando áreas por estrato...")
        valores = {}   # etiqueta -> valor original
        n_unid = {}    # etiqueta -> número de píxeles (ráster)
        area_ha = {}   # etiqueta -> área en hectáreas

        if raster:
            ras = arcpy.Raster(_ruta(capa))
            if ras.bandCount > 1:
                raise arcpy.ExecuteError("El ráster debe tener una sola banda.")
            if not ras.isInteger:
                raise arcpy.ExecuteError("El ráster debe ser de enteros (mapa de clases).")
            sr = ras.spatialReference
            if sr is None or sr.type == "Geographic":
                raise arcpy.ExecuteError(
                    "El ráster debe estar en un sistema de coordenadas proyectado "
                    "(p. ej. MAGNA-SIRGAS / Origen Nacional) para calcular áreas.")
            m_unidad = sr.metersPerUnit or 1.0
            area_celda_ha = ras.meanCellWidth * ras.meanCellHeight * m_unidad ** 2 / 10000.0
            conteo = _conteo_raster(ras)
            for v, c in conteo.items():
                et = _etiqueta(v)
                if et in excluir:
                    continue
                valores[et] = v
                n_unid[et] = c
                area_ha[et] = c * area_celda_ha
        else:
            sr = arcpy.Describe(capa).spatialReference
            tipo_area = "GEODESIC" if sr.type == "Geographic" else "PLANAR"
            with arcpy.da.SearchCursor(capa, [campo, "SHAPE@"]) as cur:
                for v, geom in cur:
                    if v is None or geom is None:
                        continue
                    et = _etiqueta(v)
                    if et in excluir:
                        continue
                    valores[et] = v
                    area_ha[et] = area_ha.get(et, 0.0) + geom.getArea(tipo_area, "HECTARES")

        # Distancia mínima en unidades del mapa
        d_mapa = None
        if dist_m:
            if sr is None or sr.type == "Geographic":
                raise arcpy.ExecuteError(
                    "Para usar distancia mínima, la capa debe estar en un sistema "
                    "de coordenadas proyectado (en metros).")
            d_mapa = dist_m / (sr.metersPerUnit or 1.0)

        clases = sorted([c for c in area_ha if area_ha[c] > 0], key=_clave_orden)
        if not clases:
            raise arcpy.ExecuteError("No se encontraron clases con área mayor que cero.")
        A = sum(area_ha[c] for c in clases)

        # ---------------- 2. Pesos y desviaciones esperadas ----------------
        W = {c: area_ha[c] / A for c in clases}
        U = {c: tabla_ua.get(c, ua_def) for c in clases}
        S = {c: math.sqrt(U[c] * (1 - U[c])) for c in clases}
        suma_WS = sum(W[c] * S[c] for c in clases)

        # ---------------- 3. Tamaño total de muestra ----------------
        if n_fijo:
            n = n_fijo
            origen_n = "fijado por el usuario"
        else:
            if raster:
                N = float(sum(n_unid[c] for c in clases))
                suma_WS2 = sum(W[c] * S[c] ** 2 for c in clases)
                n = math.ceil(suma_WS ** 2 / (se_obj ** 2 + suma_WS2 / N))
            else:
                n = math.ceil((suma_WS / se_obj) ** 2)
            origen_n = "ecuación 13 de Olofsson et al. (2014)"

        # ---------------- 4. Asignación ----------------
        asign = _asignar(metodo, n, W, S, n_min)
        if raster:
            for c in clases:
                if asign[c] > n_unid[c]:
                    arcpy.AddWarning("La clase {} solo tiene {} píxeles; se toman todos.".format(
                        c, n_unid[c]))
                    asign[c] = n_unid[c]
        n_total = sum(asign.values())

        # Precisión esperada con esta asignación
        var_OA = sum(W[c] ** 2 * U[c] * (1 - U[c]) / (asign[c] - 1)
                     for c in clases if asign[c] > 1)
        se_OA_esp = math.sqrt(var_OA)
        se_U_esp = {c: (math.sqrt(U[c] * (1 - U[c]) / (asign[c] - 1)) if asign[c] > 1 else float("nan"))
                    for c in clases}

        # ---------------- 5. Selección de puntos ----------------
        arcpy.SetProgressorLabel("Seleccionando puntos aleatorios...")
        if raster and d_mapa is None:
            puntos = _muestrear_raster(ras, asign, valores, conteo, rng)
        elif raster:
            puntos, _ = _muestrear_raster_dist(ras, asign, valores, conteo, d_mapa, rng)
        elif d_mapa is None:
            puntos = self._muestrear_poligonos(capa, campo, asign, semilla)
        else:
            puntos = []
            for k, factor in enumerate(FACTORES_CANDIDATOS):
                cand = self._muestrear_poligonos(capa, campo, asign, semilla + k, factor)
                intento, faltan = _inhibicion(cand, asign, d_mapa, rng)
                if len(intento) > len(puntos):
                    puntos = intento
                if not faltan:
                    break
        obtenidos = {}
        for clase, _, _ in puntos:
            obtenidos[clase] = obtenidos.get(clase, 0) + 1
        for c in clases:
            if obtenidos.get(c, 0) < asign[c]:
                arcpy.AddWarning(
                    "Clase {}: se pidieron {} puntos y se generaron {}. No caben más "
                    "puntos con esa distancia mínima; redúzcala.".format(
                        c, asign[c], obtenidos.get(c, 0)))
                asign[c] = obtenidos.get(c, 0)

        # Orden aleatorio de los IDs para que la interpretación sea ciega
        orden = rng.permutation(len(puntos))
        puntos = [puntos[i] for i in orden]

        # ---------------- 6. Escritura de la salida ----------------
        arcpy.SetProgressorLabel("Escribiendo puntos...")
        ruta_dir, nombre = salida.rsplit("\\", 1) if "\\" in salida else salida.rsplit("/", 1)
        arcpy.management.CreateFeatureclass(ruta_dir, nombre, "POINT", spatial_reference=sr)
        campos = [("ID_PUNTO", "LONG", None), ("CLASE_MAPA", "TEXT", 100),
                  ("PESO_WH", "DOUBLE", None), ("AREA_HA", "DOUBLE", None),
                  ("NH", "LONG", None), ("X", "DOUBLE", None), ("Y", "DOUBLE", None),
                  ("CLASE_REF", "TEXT", 100), ("OBS", "TEXT", 255)]
        for nom, tipo, largo in campos:
            arcpy.management.AddField(salida, nom, tipo, field_length=largo)

        with arcpy.da.InsertCursor(salida, ["SHAPE@XY", "ID_PUNTO", "CLASE_MAPA", "PESO_WH",
                                            "AREA_HA", "NH", "X", "Y"]) as cur:
            for i, (clase, x, y) in enumerate(puntos, start=1):
                cur.insertRow(((x, y), i, clase, W[clase], area_ha[clase], asign[clase], x, y))

        # Simbología de valores únicos por CLASE_MAPA (un color por clase)
        _simbologia_por_clase(p[11], 11, clases, asign)

        # ---------------- 7. Reporte ----------------
        enc = "{:<14}{:>14}{:>10}{:>8}{:>8}{:>8}{:>12}".format(
            "Clase", "Área (ha)", "Wh", "Ui", "Sh", "nh", "SE(Ui) esp")
        arcpy.AddMessage("\nDISEÑO DE MUESTREO ESTRATIFICADO (Olofsson et al. 2014)")
        arcpy.AddMessage("=" * len(enc))
        arcpy.AddMessage(enc)
        arcpy.AddMessage("-" * len(enc))
        for c in clases:
            arcpy.AddMessage("{:<14}{:>14,.2f}{:>10.4f}{:>8.2f}{:>8.3f}{:>8d}{:>12.4f}".format(
                c[:13], area_ha[c], W[c], U[c], S[c], asign[c], se_U_esp[c]))
        arcpy.AddMessage("-" * len(enc))
        arcpy.AddMessage("Área total: {:,.2f} ha".format(A))
        arcpy.AddMessage("Σ Wh·Sh = {:.5f}".format(suma_WS))
        arcpy.AddMessage("n calculado ({}): {}".format(origen_n, n))
        arcpy.AddMessage("Método de asignación: {}".format(metodo))
        arcpy.AddMessage("n total asignado: {}".format(n_total))
        arcpy.AddMessage("S(Ô) objetivo: {:.4f} | S(Ô) esperado con esta asignación: {:.4f}".format(
            se_obj, se_OA_esp))
        if dist_m:
            arcpy.AddMessage("Distancia mínima entre puntos: {:g} m (selección aleatoria "
                             "secuencial con distancia mínima)".format(dist_m))
        else:
            arcpy.AddMessage("Distancia mínima entre puntos: sin restricción "
                             "(muestreo aleatorio simple por estrato)")
        arcpy.AddMessage("Puntos generados: {}".format(len(puntos)))

        if csv_out:
            with open(csv_out, "w", newline="", encoding="utf-8-sig") as f:
                wr = csv.writer(f, delimiter=";")
                wr.writerow(["Clase", "Pixeles", "Area_ha", "Wh", "Ui_esperada", "Sh",
                             "Wh_Sh", "nh", "SE_Ui_esperado"])
                for c in clases:
                    wr.writerow([c, n_unid.get(c, ""), round(area_ha[c], 4), round(W[c], 6),
                                 U[c], round(S[c], 6), round(W[c] * S[c], 6), asign[c],
                                 round(se_U_esp[c], 6)])
                wr.writerow([])
                wr.writerow(["Area_total_ha", round(A, 4)])
                wr.writerow(["Suma_WhSh", round(suma_WS, 6)])
                wr.writerow(["SE_objetivo_OA", se_obj])
                wr.writerow(["n_calculado", n])
                wr.writerow(["n_total_asignado", n_total])
                wr.writerow(["SE_OA_esperado", round(se_OA_esp, 6)])
                wr.writerow(["Metodo_asignacion", metodo])
                wr.writerow(["Semilla", semilla])
                wr.writerow(["Distancia_minima_m", dist_m if dist_m else "sin restriccion"])
            arcpy.AddMessage("Tabla de diseño: {}".format(csv_out))
        return

    # ------------------------------------------------------------------
    @staticmethod
    def _muestrear_poligonos(capa, campo, asign, semilla, factor=1):
        """Disuelve por clase y genera nh·factor puntos aleatorios en cada estrato.

        Con factor > 1 los puntos son candidatos a los que luego se aplica la
        distancia mínima (_inhibicion)."""
        disuelto = r"memory\estratos_olofsson"
        arcpy.analysis.PairwiseDissolve(capa, disuelto, campo)
        arcpy.management.AddField(disuelto, "NPTS", "LONG")
        oid_a_clase = {}
        with arcpy.da.UpdateCursor(disuelto, ["OID@", campo, "NPTS"]) as cur:
            for oid, v, _ in cur:
                et = _etiqueta(v) if v is not None else None
                nh = asign.get(et, 0) * factor if et is not None else 0
                if nh <= 0:
                    cur.deleteRow()
                    continue
                oid_a_clase[oid] = et
                cur.updateRow((oid, v, nh))

        arcpy.env.randomGenerator = "{} MERSENNE_TWISTER".format(semilla)
        tmp = arcpy.management.CreateRandomPoints(
            "memory", "pts_olofsson", disuelto, None, "NPTS", None)[0]

        puntos = []
        with arcpy.da.SearchCursor(tmp, ["CID", "SHAPE@XY"]) as cur:
            for cid, (x, y) in cur:
                if cid in oid_a_clase:
                    puntos.append((oid_a_clase[cid], x, y))
        arcpy.management.Delete(disuelto)
        arcpy.management.Delete(tmp)
        return puntos


# ===========================================================================
# FASES 2 Y 3 DE OLOFSSON ET AL. (2014)
# ===========================================================================
#  Fase 2 - Diseño de respuesta: prepara la capa para interpretar cada punto
#           (capa ciega, listas desplegables, campos de control, unidad de
#           evaluación del tamaño del píxel, reglas para mapas de cambio).
#  Fase 3 - Análisis: matriz de error ponderada por área, áreas estimadas
#           con su error estándar e intervalo de confianza, y exactitudes
#           global, de usuario y de productor (ecuaciones 2 a 11 del artículo).
# ===========================================================================

TIPOS_MAPA = ["Temático de una fecha", "Mapa de cambio (dos fechas)"]
CONFIANZAS = [("Alta", "Alta"), ("Media", "Media"), ("Baja", "Baja")]
CAMPOS_ID = ("ID_PUNTO", "ID")
SIN_INTERPRETAR = ("", "-1", "NONE", "NULL")
NIVELES = {"90 %": 1.6449, "95 %": 1.96, "99 %": 2.5758}
TRATAMIENTO = ["Detener y listar los puntos faltantes",
               "Excluirlos del análisis y advertir"]


# ------------------------------- utilidades --------------------------------
def _nombres_campos(capa):
    try:
        return [f.name for f in arcpy.ListFields(capa)]
    except Exception:
        return []


def _buscar_campo(capa, candidatos):
    nombres = {n.upper(): n for n in _nombres_campos(capa)}
    for c in candidatos:
        if c.upper() in nombres:
            return nombres[c.upper()]
    return None


def _campo_id(capa):
    """Campo con el identificador del punto (ID_PUNTO en ArcGIS, ID en GEE)."""
    return _buscar_campo(capa, CAMPOS_ID) or "OID@"


def _ref_valida(v):
    """Normaliza una clase de referencia; devuelve None si no está interpretada."""
    if v is None:
        return None
    et = _etiqueta(v)
    return None if et.upper() in SIN_INTERPRETAR else et


def _filas_tabla(param):
    """Filas de un GPValueTable como listas de texto ('' si está vacía)."""
    filas = []
    for fila in (param.values or []):
        filas.append([("" if v is None else _etiqueta(v)) for v in fila])
    return filas


def _dividir_ruta(ruta):
    ruta = ruta.replace("/", "\\")
    return ruta.rsplit("\\", 1)


def _en_gdb(ruta):
    return ".gdb" in ruta.lower().replace("/", "\\").rsplit("\\", 1)[0]


def _crear_dominio(gdb, nombre, descripcion, pares):
    """Crea un dominio de valores codificados (texto). Si ya existe y no se
    puede borrar porque está en uso, usa un nombre con sufijo."""
    existentes = []
    try:
        existentes = [d.name for d in arcpy.da.ListDomains(gdb)]
    except Exception:
        pass
    final = nombre
    if nombre in existentes:
        try:
            arcpy.management.DeleteDomain(gdb, nombre)
        except Exception:
            k = 2
            while "{}_{}".format(nombre, k) in existentes:
                k += 1
            final = "{}_{}".format(nombre, k)
    arcpy.management.CreateDomain(gdb, final, descripcion, "TEXT", "CODED")
    for codigo, desc in pares:
        arcpy.management.AddCodedValueToDomain(gdb, final, codigo, desc or codigo)
    return final


def _cuadrado(x, y, lado_m, sr):
    """Polígono cuadrado centrado en (x, y) con lado en metros."""
    if sr is not None and sr.type == "Geographic":
        mitad_y = (lado_m / 2.0) / 110540.0
        mitad_x = (lado_m / 2.0) / (111320.0 * max(math.cos(math.radians(y)), 1e-6))
    else:
        mpu = (sr.metersPerUnit if sr is not None and sr.metersPerUnit else 1.0)
        mitad_x = mitad_y = (lado_m / 2.0) / mpu
    pts = [arcpy.Point(x - mitad_x, y - mitad_y), arcpy.Point(x - mitad_x, y + mitad_y),
           arcpy.Point(x + mitad_x, y + mitad_y), arcpy.Point(x + mitad_x, y - mitad_y),
           arcpy.Point(x - mitad_x, y - mitad_y)]
    return arcpy.Polygon(arcpy.Array(pts), sr)


# --------------------- cálculos de la Fase 3 (sin arcpy) --------------------
def _analisis_olofsson(clases_mapa, area_mapa, pares, z=1.96):
    """Estimación de áreas y exactitud según Olofsson et al. (2014).

    clases_mapa : lista de clases del mapa (estratos)
    area_mapa   : dict clase -> área cartografiada (cualquier unidad: ha, píxeles)
    pares       : lista de (clase_mapa, clase_referencia) de los puntos
    z           : valor crítico para el intervalo de confianza (1.96 = 95 %)
    """
    nan = float("nan")
    filas = list(clases_mapa)
    extra = sorted({r for _, r in pares if r not in filas}, key=_clave_orden)
    cols = filas + extra
    K = len(cols)
    idx = {c: k for k, c in enumerate(cols)}

    n = [[0] * K for _ in filas]
    for m, r in pares:
        n[idx[m]][idx[r]] += 1
    ni = [sum(fila) for fila in n]

    A = float(sum(area_mapa[c] for c in filas))
    W = [area_mapa[c] / A for c in filas]
    Nm = [area_mapa[c] for c in filas]          # área cartografiada por estrato

    # Matriz de proporciones de área: p_ij = W_i * n_ij / n_i.
    p = [[(W[i] * n[i][j] / ni[i]) if ni[i] > 0 else 0.0 for j in range(K)]
         for i in range(len(filas))]
    p_col = [sum(p[i][j] for i in range(len(filas))) for j in range(K)]

    # Área estimada y su error estándar (ecuaciones 9 a 11)
    area_est, se_area, se_p = [], [], []
    for j in range(K):
        v = 0.0
        for i in range(len(filas)):
            if ni[i] > 1:
                v += (W[i] * p[i][j] - p[i][j] ** 2) / (ni[i] - 1)
        se_p.append(math.sqrt(max(v, 0.0)))
        area_est.append(A * p_col[j])
        se_area.append(A * se_p[j])

    # Exactitud global (ecuaciones 1 y 5)
    OA = sum(p[i][idx[c]] for i, c in enumerate(filas))
    vOA = 0.0
    for i, c in enumerate(filas):
        if ni[i] > 1:
            Ui = n[i][idx[c]] / ni[i]
            vOA += W[i] ** 2 * Ui * (1 - Ui) / (ni[i] - 1)
    se_OA = math.sqrt(vOA)

    # Exactitud de usuario (ecuaciones 2 y 6)
    UA, se_UA = {}, {}
    for i, c in enumerate(filas):
        if ni[i] > 0:
            Ui = n[i][idx[c]] / ni[i]
            UA[c] = Ui
            se_UA[c] = math.sqrt(Ui * (1 - Ui) / (ni[i] - 1)) if ni[i] > 1 else nan
        else:
            UA[c], se_UA[c] = nan, nan

    # Exactitud de productor (ecuaciones 3 y 7)
    PA, se_PA = {}, {}
    for j, c in enumerate(cols):
        if p_col[j] <= 0:
            PA[c], se_PA[c] = nan, nan
            continue
        jj = filas.index(c) if c in filas else None
        Pj = (p[jj][j] / p_col[j]) if jj is not None else 0.0
        Nj_est = sum(Nm[i] * n[i][j] / ni[i] for i in range(len(filas)) if ni[i] > 0)
        t1 = 0.0
        if jj is not None and ni[jj] > 1:
            Uj = n[jj][j] / ni[jj]
            t1 = Nm[jj] ** 2 * (1 - Pj) ** 2 * Uj * (1 - Uj) / (ni[jj] - 1)
        t2 = 0.0
        for i in range(len(filas)):
            if i == jj or ni[i] <= 1:
                continue
            f = n[i][j] / ni[i]
            t2 += Nm[i] ** 2 * f * (1 - f) / (ni[i] - 1)
        t2 *= Pj ** 2
        PA[c] = Pj
        se_PA[c] = math.sqrt((t1 + t2) / Nj_est ** 2) if Nj_est > 0 else nan

    avisos = []
    for i, c in enumerate(filas):
        if ni[i] == 0:
            avisos.append("La clase {} del mapa no tiene puntos interpretados; "
                          "no se puede estimar su exactitud.".format(c))
        elif ni[i] == 1:
            avisos.append("La clase {} del mapa tiene un solo punto; sus errores "
                          "estándar no se pueden calcular.".format(c))
    for c in extra:
        avisos.append("La clase de referencia {} no existe en el mapa; se incluye "
                      "como columna adicional con área cartografiada 0.".format(c))

    return {"filas": filas, "cols": cols, "n": n, "ni": ni, "W": W, "A": A,
            "p": p, "p_col": p_col, "area_mapa": [area_mapa.get(c, 0.0) for c in cols],
            "area_est": area_est, "se_area": se_area, "se_p": se_p,
            "ic_area": [z * s for s in se_area],
            "OA": OA, "se_OA": se_OA, "UA": UA, "se_UA": se_UA,
            "PA": PA, "se_PA": se_PA, "z": z, "avisos": avisos,
            "n_total": sum(ni)}


def _reglas_desde_tabla(tabla):
    reglas = {}
    if not tabla:
        return reglas
    campos = _nombres_campos(tabla)
    up = {c.upper(): c for c in campos}
    req = ("COB_INICIAL", "COB_FINAL", "CLASE_MAPA")
    if not all(r in up for r in req):
        raise arcpy.ExecuteError(
            "La tabla de reglas debe tener los campos COB_INICIAL, COB_FINAL y CLASE_MAPA.")
    with arcpy.da.SearchCursor(tabla, [up[r] for r in req]) as cur:
        for a, b, c in cur:
            if a is None or b is None:
                continue
            clase = _ref_valida(c)
            reglas[(_etiqueta(a), _etiqueta(b))] = clase
    return reglas


def _fmt(v, d=4):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "-"
    return ("{:." + str(d) + "f}").format(v)


def _num_es(v, d=4):
    """Número con coma decimal para el CSV (Excel en español)."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    return ("{:." + str(d) + "f}").format(v).replace(".", ",")


# ---------------------------------------------------------------------------
# FASE 2
# ---------------------------------------------------------------------------
class PrepararInterpretacion(object):
    def __init__(self):
        self.label = "Fase 2 - Preparar interpretación (diseño de respuesta)"
        self.description = (
            "Prepara la capa de puntos de la Fase 1 para la interpretación de "
            "referencia según Olofsson et al. (2014): crea una capa ciega (sin la "
            "clase del mapa), listas desplegables con la leyenda, campos de control "
            "y la unidad de evaluación del tamaño del píxel. Para mapas de cambio, "
            "el intérprete registra la cobertura en cada fecha y la clase de "
            "referencia se deriva con una tabla de reglas.")
        self.canRunInBackground = False

    def getParameterInfo(self):
        p0 = arcpy.Parameter(
            displayName="Puntos de muestreo (salida de la Fase 1)", name="puntos",
            datatype=["GPFeatureLayer", "DEFeatureClass"],
            parameterType="Required", direction="Input")

        p1 = arcpy.Parameter(
            displayName="Tipo de mapa evaluado", name="tipo_mapa",
            datatype="GPString", parameterType="Required", direction="Input")
        p1.filter.type = "ValueList"
        p1.filter.list = TIPOS_MAPA
        p1.value = TIPOS_MAPA[0]

        p2 = arcpy.Parameter(
            displayName="Leyenda del mapa (código y nombre de cada clase)",
            name="leyenda", datatype="GPValueTable",
            parameterType="Required", direction="Input")
        p2.columns = [["GPString", "Código"], ["GPString", "Nombre de la clase"]]

        p3 = arcpy.Parameter(
            displayName="Coberturas a interpretar en cada fecha (solo mapas de cambio)",
            name="coberturas", datatype="GPValueTable",
            parameterType="Optional", direction="Input")
        p3.columns = [["GPString", "Código"], ["GPString", "Nombre de la cobertura"]]

        p4 = arcpy.Parameter(
            displayName="Reglas: cobertura inicial + cobertura final = clase del mapa "
                        "(solo mapas de cambio)",
            name="reglas", datatype="GPValueTable",
            parameterType="Optional", direction="Input")
        p4.columns = [["GPString", "Cobertura inicial"], ["GPString", "Cobertura final"],
                      ["GPString", "Clase del mapa (código)"]]

        p5 = arcpy.Parameter(
            displayName="Tamaño de la unidad de evaluación en metros (0 = no crear)",
            name="tam_unidad", datatype="GPDouble",
            parameterType="Optional", direction="Input")
        p5.value = 30

        p6 = arcpy.Parameter(
            displayName="Imagen de referencia (única o de la fecha inicial)",
            name="img_ini", datatype=["DERasterDataset", "GPRasterLayer"],
            parameterType="Optional", direction="Input")

        p7 = arcpy.Parameter(
            displayName="Imagen de referencia de la fecha final (solo mapas de cambio)",
            name="img_fin", datatype=["DERasterDataset", "GPRasterLayer"],
            parameterType="Optional", direction="Input")

        p8 = arcpy.Parameter(
            displayName="Capa de interpretación de salida (en una geodatabase)",
            name="salida", datatype="DEFeatureClass",
            parameterType="Required", direction="Output")

        return [p0, p1, p2, p3, p4, p5, p6, p7, p8]

    def isLicensed(self):
        return True

    def updateParameters(self, p):
        cambio = p[1].valueAsText == TIPOS_MAPA[1]
        p[3].enabled = cambio
        p[4].enabled = cambio
        p[7].enabled = cambio

        # Leyenda: se llena con las clases que tienen los puntos
        if p[0].value and p[0].altered and not p[0].hasBeenValidated:
            campo_c = _buscar_campo(p[0].value, ["CLASE_MAPA"])
            campo_n = _buscar_campo(p[0].value, ["NOMBRE"])
            if campo_c:
                clases = {}
                try:
                    campos = [campo_c] + ([campo_n] if campo_n else [])
                    with arcpy.da.SearchCursor(p[0].value, campos) as cur:
                        for fila in cur:
                            if fila[0] is None:
                                continue
                            et = _etiqueta(fila[0])
                            nombre = (fila[1] if campo_n and fila[1] else "")
                            if et not in clases or (nombre and not clases[et]):
                                clases[et] = nombre
                except Exception:
                    clases = {}
                if clases:
                    p[2].values = [[c, clases[c]] for c in sorted(clases, key=_clave_orden)]

        # Reglas: todas las combinaciones de coberturas inicial y final
        if cambio and p[3].altered and not p[3].hasBeenValidated:
            cobs = [f[0] for f in _filas_tabla(p[3]) if f and f[0]]
            previas = {(f[0], f[1]): (f[2] if len(f) > 2 else "")
                       for f in _filas_tabla(p[4]) if len(f) >= 2}
            if cobs:
                p[4].values = [[a, b, previas.get((a, b), "")] for a in cobs for b in cobs]
        return

    def updateMessages(self, p):
        if p[0].value:
            try:
                tipo_geom = arcpy.Describe(p[0].value).shapeType
            except Exception:
                tipo_geom = "Point"
            if tipo_geom not in ("Point", "Multipoint"):
                p[0].setErrorMessage("La capa debe ser de puntos (salida de la Fase 1).")
            elif not _buscar_campo(p[0].value, ["CLASE_MAPA"]):
                p[0].setErrorMessage("La capa debe tener el campo CLASE_MAPA (salida de la Fase 1).")
        if p[8].valueAsText and not _en_gdb(p[8].valueAsText):
            p[8].setErrorMessage("Guarde la salida dentro de una geodatabase (.gdb): "
                                 "las listas desplegables (dominios) solo funcionan allí.")
        leyenda = [f[0] for f in _filas_tabla(p[2]) if f and f[0]]
        if p[2].values is not None and not leyenda:
            p[2].setErrorMessage("Indique al menos una clase en la leyenda.")
        if len(set(leyenda)) != len(leyenda):
            p[2].setErrorMessage("Hay códigos repetidos en la leyenda.")

        if p[1].valueAsText == TIPOS_MAPA[1]:
            cobs = [f[0] for f in _filas_tabla(p[3]) if f and f[0]]
            if len(cobs) < 2:
                p[3].setErrorMessage("Para un mapa de cambio indique al menos dos "
                                     "coberturas (por ejemplo: Manglar y No manglar).")
            elif len(set(cobs)) != len(cobs):
                p[3].setErrorMessage("Hay códigos de cobertura repetidos.")
            reglas = _filas_tabla(p[4])
            if cobs and not reglas:
                p[4].setErrorMessage("Indique las reglas que convierten las coberturas "
                                     "de las dos fechas en una clase del mapa.")
            vacias = []
            for f in reglas:
                if len(f) < 3:
                    continue
                if f[0] and f[0] not in cobs or f[1] and f[1] not in cobs:
                    p[4].setErrorMessage("La regla {} → {} usa una cobertura que no está "
                                         "en la lista de coberturas.".format(f[0], f[1]))
                    break
                if f[2] and f[2] not in leyenda:
                    p[4].setErrorMessage("La regla {} → {} da la clase {}, que no está "
                                         "en la leyenda.".format(f[0], f[1], f[2]))
                    break
                if not f[2]:
                    vacias.append("{}→{}".format(f[0], f[1]))
            else:
                if vacias:
                    p[4].setWarningMessage(
                        "Combinaciones sin clase ({}): si un punto cae en una de ellas, "
                        "la Fase 3 lo reportará para revisarlo.".format(", ".join(vacias)))
        if p[5].value is not None and p[5].value < 0:
            p[5].setErrorMessage("El tamaño debe ser 0 o mayor.")
        return

    def execute(self, p, messages):
        arcpy.env.overwriteOutput = True
        capa = p[0].value
        cambio = p[1].valueAsText == TIPOS_MAPA[1]
        leyenda = [(f[0], f[1] if len(f) > 1 else "") for f in _filas_tabla(p[2]) if f and f[0]]
        cobs = [(f[0], f[1] if len(f) > 1 else "") for f in _filas_tabla(p[3]) if f and f[0]]
        reglas = [f for f in _filas_tabla(p[4]) if len(f) >= 2 and f[0] and f[1]]
        tam = float(p[5].value) if p[5].value is not None else 0.0
        img_ini = p[6].valueAsText if p[6].value else None
        img_fin = p[7].valueAsText if (cambio and p[7].value) else None
        salida = p[8].valueAsText
        gdb, nombre = _dividir_ruta(salida)

        sr = arcpy.Describe(capa).spatialReference
        campo_id = _campo_id(capa)
        puntos = []
        with arcpy.da.SearchCursor(capa, [campo_id, "SHAPE@XY"]) as cur:
            for pid, (x, y) in cur:
                puntos.append((int(pid), x, y))
        puntos.sort()
        if not puntos:
            raise arcpy.ExecuteError("La capa de puntos está vacía.")
        if len({q[0] for q in puntos}) != len(puntos):
            raise arcpy.ExecuteError("Hay identificadores de punto repetidos en el campo {}."
                                     .format(campo_id))

        # 1. Capa ciega (sin CLASE_MAPA ni pesos)
        arcpy.SetProgressorLabel("Creando la capa de interpretación...")
        for ruta in (salida, salida + "_unidades", salida + "_reglas"):
            if arcpy.Exists(ruta):
                arcpy.management.Delete(ruta)
        arcpy.management.CreateFeatureclass(gdb, nombre, "POINT", spatial_reference=sr)
        campos = [("ID_PUNTO", "LONG", None, "Identificador del punto")]
        if cambio:
            campos += [("COB_INICIAL", "TEXT", 50, "Cobertura en la fecha inicial"),
                       ("COB_FINAL", "TEXT", 50, "Cobertura en la fecha final")]
        campos += [("CLASE_REF", "TEXT", 100, "Clase de referencia"),
                   ("CONFIANZA", "TEXT", 10, "Confianza de la interpretación"),
                   ("INTERPRETE", "TEXT", 50, "Intérprete"),
                   ("FECHA_INT", "DATE", None, "Fecha de interpretación"),
                   ("FUENTE_REF", "TEXT", 100, "Fuente de referencia"),
                   ("OBS", "TEXT", 255, "Observaciones")]
        for nom, tipo, largo, alias in campos:
            arcpy.management.AddField(salida, nom, tipo, field_length=largo, field_alias=alias)

        with arcpy.da.InsertCursor(salida, ["SHAPE@XY", "ID_PUNTO"]) as cur:
            for pid, x, y in puntos:
                cur.insertRow(((x, y), pid))

        # 2. Listas desplegables (dominios)
        arcpy.SetProgressorLabel("Creando listas desplegables...")
        d_clase = _crear_dominio(gdb, nombre + "_clase", "Clases del mapa",
                                 [(c, "{} - {}".format(c, n) if n else c) for c, n in leyenda])
        arcpy.management.AssignDomainToField(salida, "CLASE_REF", d_clase)
        d_conf = _crear_dominio(gdb, nombre + "_confianza", "Confianza", CONFIANZAS)
        arcpy.management.AssignDomainToField(salida, "CONFIANZA", d_conf)
        if cambio:
            d_cob = _crear_dominio(gdb, nombre + "_cobertura", "Coberturas",
                                   [(c, "{} - {}".format(c, n) if n else c) for c, n in cobs])
            arcpy.management.AssignDomainToField(salida, "COB_INICIAL", d_cob)
            arcpy.management.AssignDomainToField(salida, "COB_FINAL", d_cob)

            # 3. Tabla de reglas (la usa la Fase 3)
            tabla = salida + "_reglas"
            arcpy.management.CreateTable(gdb, nombre + "_reglas")
            for nom in ("COB_INICIAL", "COB_FINAL", "CLASE_MAPA"):
                arcpy.management.AddField(tabla, nom, "TEXT", field_length=100)
            with arcpy.da.InsertCursor(tabla, ["COB_INICIAL", "COB_FINAL", "CLASE_MAPA"]) as cur:
                for f in reglas:
                    cur.insertRow((f[0], f[1], f[2] if len(f) > 2 and f[2] else None))

        # 4. Unidades de evaluación (cuadrado del tamaño del píxel)
        unidades = None
        if tam > 0:
            arcpy.SetProgressorLabel("Creando las unidades de evaluación...")
            unidades = salida + "_unidades"
            arcpy.management.CreateFeatureclass(gdb, nombre + "_unidades", "POLYGON",
                                                spatial_reference=sr)
            arcpy.management.AddField(unidades, "ID_PUNTO", "LONG")
            with arcpy.da.InsertCursor(unidades, ["SHAPE@", "ID_PUNTO"]) as cur:
                for pid, x, y in puntos:
                    cur.insertRow((_cuadrado(x, y, tam, sr), pid))

        # 5. Imágenes y unidades al mapa activo (la capa de salida la agrega ArcGIS)
        try:
            mapa = arcpy.mp.ArcGISProject("CURRENT").activeMap
        except Exception:
            mapa = None
        if mapa is not None:
            for img in (img_ini, img_fin):
                if img:
                    try:
                        mapa.addDataFromPath(img)
                    except Exception:
                        arcpy.AddWarning("No se pudo agregar la imagen {} al mapa.".format(img))
            if unidades:
                try:
                    lyr = mapa.addDataFromPath(unidades)
                    sym = lyr.symbology
                    sym.renderer.symbol.color = {"RGB": [0, 0, 0, 0]}
                    sym.renderer.symbol.outlineColor = {"RGB": [255, 255, 0, 100]}
                    sym.renderer.symbol.outlineWidth = 1.5
                    lyr.symbology = sym
                except Exception:
                    arcpy.AddWarning("Agregue la capa {} al mapa y quítele el relleno "
                                     "para ver la imagen debajo.".format(unidades))

        # 6. Mensajes
        arcpy.AddMessage("\nCAPA DE INTERPRETACIÓN LISTA (Fase 2, Olofsson et al. 2014)")
        arcpy.AddMessage("Puntos: {}  |  Tipo de mapa: {}".format(len(puntos), p[1].valueAsText))
        arcpy.AddMessage("La capa es ciega: no contiene la clase del mapa. La Fase 3 la "
                         "recupera de los puntos de la Fase 1 por el campo ID_PUNTO.")
        if cambio:
            arcpy.AddMessage("Interprete COB_INICIAL y COB_FINAL en cada punto. CLASE_REF "
                             "la calcula la Fase 3 con la tabla {}_reglas.".format(nombre))
        else:
            arcpy.AddMessage("Interprete CLASE_REF en cada punto.")
        arcpy.AddMessage("Registre también CONFIANZA, INTERPRETE, FECHA_INT y FUENTE_REF. "
                         "Recorra los puntos en orden de ID_PUNTO y guarde las ediciones "
                         "con frecuencia (Editar > Guardar).")
        if unidades:
            arcpy.AddMessage("Unidades de evaluación ({} × {} m): {}".format(
                _fmt(tam, 0), _fmt(tam, 0), unidades))
        return


# ---------------------------------------------------------------------------
# FASE 3
# ---------------------------------------------------------------------------
class EstimacionAreasExactitud(object):
    def __init__(self):
        self.label = "Fase 3 - Estimación de áreas y exactitud"
        self.description = (
            "Calcula, con los puntos interpretados, la matriz de error ponderada por "
            "área, el área estimada de cada clase con su error estándar e intervalo de "
            "confianza, y las exactitudes global, de usuario y de productor, según "
            "Olofsson et al. (2014).")
        self.canRunInBackground = False

    def getParameterInfo(self):
        p0 = arcpy.Parameter(
            displayName="Puntos de muestreo de la Fase 1", name="puntos",
            datatype=["GPFeatureLayer", "DEFeatureClass", "GPTableView", "DETable"],
            parameterType="Required", direction="Input")

        p1 = arcpy.Parameter(
            displayName="Capa interpretada de la Fase 2 (vacío = usar CLASE_REF de los "
                        "puntos de la Fase 1)",
            name="interpretada",
            datatype=["GPFeatureLayer", "DEFeatureClass", "GPTableView", "DETable"],
            parameterType="Optional", direction="Input")

        p2 = arcpy.Parameter(
            displayName="Tabla de reglas de cambio (solo mapas de cambio)",
            name="reglas", datatype=["GPTableView", "DETable"],
            parameterType="Optional", direction="Input")

        p3 = arcpy.Parameter(
            displayName="Nivel de confianza", name="nivel",
            datatype="GPString", parameterType="Required", direction="Input")
        p3.filter.type = "ValueList"
        p3.filter.list = list(NIVELES.keys())
        p3.value = "95 %"

        p4 = arcpy.Parameter(
            displayName="Puntos sin interpretar", name="faltantes",
            datatype="GPString", parameterType="Required", direction="Input")
        p4.filter.type = "ValueList"
        p4.filter.list = TRATAMIENTO
        p4.value = TRATAMIENTO[0]

        p5 = arcpy.Parameter(
            displayName="Archivo de resultados (.xlsx o .csv)", name="resultados",
            datatype="DEFile", parameterType="Optional", direction="Output")
        p5.filter.list = ["xlsx", "csv"]

        return [p0, p1, p2, p3, p4, p5]

    def isLicensed(self):
        return True

    def updateParameters(self, p):
        # Busca la tabla de reglas que creó la Fase 2 junto a la capa interpretada
        if p[1].value and p[1].altered and not p[1].hasBeenValidated and not p[2].value:
            try:
                ruta = _ruta(p[1].value)
                if arcpy.Exists(ruta + "_reglas") and \
                        _buscar_campo(p[1].value, ["COB_INICIAL"]):
                    p[2].value = ruta + "_reglas"
            except Exception:
                pass
        return

    def updateMessages(self, p):
        if p[0].value:
            if not _buscar_campo(p[0].value, ["CLASE_MAPA"]):
                p[0].setErrorMessage("Los puntos deben tener el campo CLASE_MAPA.")
            elif not _buscar_campo(p[0].value, ["AREA_HA"]):
                p[0].setErrorMessage("Los puntos deben tener el campo AREA_HA "
                                     "(área de cada clase, escrito por la Fase 1).")
            elif not p[1].value and not _buscar_campo(p[0].value, ["CLASE_REF"]):
                p[0].setErrorMessage("Indique la capa interpretada de la Fase 2 o use "
                                     "puntos con el campo CLASE_REF.")
        if p[1].value:
            if not _buscar_campo(p[1].value, CAMPOS_ID):
                p[1].setErrorMessage("La capa interpretada debe tener el campo ID_PUNTO.")
            elif not (_buscar_campo(p[1].value, ["CLASE_REF"]) or
                      _buscar_campo(p[1].value, ["COB_INICIAL"])):
                p[1].setErrorMessage("La capa interpretada no tiene CLASE_REF ni "
                                     "COB_INICIAL/COB_FINAL.")
            elif _buscar_campo(p[1].value, ["COB_INICIAL"]) and not p[2].value:
                p[2].setWarningMessage("La capa tiene COB_INICIAL y COB_FINAL: indique la "
                                       "tabla de reglas para calcular CLASE_REF.")
        return

    def execute(self, p, messages):
        puntos = p[0].value
        interp = p[1].value if p[1].value else None
        tabla_reglas = p[2].valueAsText if p[2].value else None
        z = NIVELES.get(p[3].valueAsText, 1.96)
        excluir_faltantes = p[4].valueAsText == TRATAMIENTO[1]
        salida = p[5].valueAsText if p[5].value else None

        # 1. Clase del mapa y área de cada estrato (Fase 1)
        id1 = _campo_id(puntos)
        c_mapa = _buscar_campo(puntos, ["CLASE_MAPA"])
        c_area = _buscar_campo(puntos, ["AREA_HA"])
        c_ref1 = _buscar_campo(puntos, ["CLASE_REF"])
        campos = [id1, c_mapa, c_area] + ([c_ref1] if (c_ref1 and not interp) else [])
        mapa_de, ref_de, area_mapa = {}, {}, {}
        with arcpy.da.SearchCursor(puntos, campos) as cur:
            for fila in cur:
                pid, cm, ah = int(fila[0]), _etiqueta(fila[1]), fila[2]
                mapa_de[pid] = cm
                if ah is not None:
                    if cm in area_mapa and abs(area_mapa[cm] - float(ah)) > 1e-6 * max(1.0, ah):
                        arcpy.AddWarning("La clase {} tiene valores distintos de AREA_HA; "
                                         "se usa el primero.".format(cm))
                    area_mapa.setdefault(cm, float(ah))
                if len(fila) > 3:
                    ref_de[pid] = _ref_valida(fila[3])
        sin_area = [c for c in set(mapa_de.values()) if c not in area_mapa]
        if sin_area:
            raise arcpy.ExecuteError("Las clases {} no tienen AREA_HA.".format(
                ", ".join(sorted(sin_area, key=_clave_orden))))

        # 2. Clase de referencia (Fase 2)
        revisar = []
        if interp:
            id2 = _campo_id(interp)
            c_ref = _buscar_campo(interp, ["CLASE_REF"])
            c_ci = _buscar_campo(interp, ["COB_INICIAL"])
            c_cf = _buscar_campo(interp, ["COB_FINAL"])
            reglas = _reglas_desde_tabla(tabla_reglas) if (tabla_reglas and c_ci and c_cf) else None
            if reglas is not None and not c_ref:
                raise arcpy.ExecuteError("La capa interpretada no tiene el campo CLASE_REF "
                                         "para escribir la clase calculada.")
            if reglas is not None:
                # Mapa de cambio: CLASE_REF = regla(COB_INICIAL, COB_FINAL)
                n_calc = 0
                with arcpy.da.UpdateCursor(interp, [id2, c_ci, c_cf, c_ref]) as cur:
                    for pid, ci_raw, cf_raw, cr in cur:
                        ci, cf = _ref_valida(ci_raw), _ref_valida(cf_raw)
                        nueva = None
                        if ci and cf:
                            if (ci, cf) in reglas and reglas[(ci, cf)]:
                                nueva = reglas[(ci, cf)]
                            else:
                                revisar.append("ID {}: {} → {} no tiene clase en las reglas"
                                               .format(int(pid), ci, cf))
                        if _ref_valida(cr) != nueva:
                            cur.updateRow((pid, ci_raw, cf_raw, nueva))
                        ref_de[int(pid)] = nueva
                        n_calc += 1 if nueva else 0
                arcpy.AddMessage("CLASE_REF calculada con las reglas en {} puntos.".format(n_calc))
            else:
                with arcpy.da.SearchCursor(interp, [id2, c_ref]) as cur:
                    for pid, cr in cur:
                        ref_de[int(pid)] = _ref_valida(cr)

        # 3. Puntos sin interpretar
        faltan = sorted(pid for pid in mapa_de if not ref_de.get(pid))
        if revisar:
            arcpy.AddWarning("Combinaciones de coberturas sin clase en las reglas:\n  " +
                             "\n  ".join(revisar[:50]) + ("\n  ..." if len(revisar) > 50 else ""))
        if faltan:
            lista = ", ".join(str(x) for x in faltan[:60]) + (" ..." if len(faltan) > 60 else "")
            if not excluir_faltantes:
                raise arcpy.ExecuteError(
                    "{} de {} puntos no tienen clase de referencia. IDs: {}".format(
                        len(faltan), len(mapa_de), lista))
            arcpy.AddWarning("Se excluyen {} puntos sin clase de referencia (IDs: {}). "
                             "Excluir puntos puede sesgar ligeramente los resultados."
                             .format(len(faltan), lista))
        pares = [(mapa_de[pid], ref_de[pid]) for pid in sorted(mapa_de) if ref_de.get(pid)]
        if not pares:
            raise arcpy.ExecuteError("No hay puntos interpretados.")

        # 4. Cálculos
        clases = sorted(area_mapa, key=_clave_orden)
        r = _analisis_olofsson(clases, area_mapa, pares, z)
        for a in r["avisos"]:
            arcpy.AddWarning(a)
        self._reporte(r, p[3].valueAsText)
        if salida:
            if salida.lower().endswith(".xlsx"):
                try:
                    self._excel(r, salida, p[3].valueAsText)
                except ImportError:
                    salida = salida[:-5] + ".csv"
                    arcpy.AddWarning("No está disponible openpyxl; se escribe un CSV.")
                    self._csv(r, salida, p[3].valueAsText)
            else:
                self._csv(r, salida, p[3].valueAsText)
            arcpy.AddMessage("Resultados: {}".format(salida))
        return

    # ------------------------------------------------------------------
    @staticmethod
    def _tablas(r, nivel):
        """Tablas de resultados como listas de filas (para reporte, CSV y Excel)."""
        filas, cols = r["filas"], r["cols"]
        conteos = [["Mapa \\ Referencia"] + cols + ["Total n_i", "Área (ha)", "W_i"]]
        for i, c in enumerate(filas):
            conteos.append([c] + r["n"][i] + [r["ni"][i], r["area_mapa"][i], r["W"][i]])
        conteos.append(["Total"] + [sum(r["n"][i][j] for i in range(len(filas)))
                                    for j in range(len(cols))] + [r["n_total"], r["A"], 1.0])

        prop = [["Mapa \\ Referencia"] + cols + ["Total (W_i)"]]
        for i, c in enumerate(filas):
            prop.append([c] + r["p"][i] + [r["W"][i]])
        prop.append(["Total"] + r["p_col"] + [1.0])

        areas = [["Clase", "Área del mapa (ha)", "Área estimada (ha)", "Error estándar (ha)",
                  "IC {} ± (ha)".format(nivel), "Límite inferior (ha)", "Límite superior (ha)",
                  "Proporción estimada", "Diferencia estimada - mapa (ha)"]]
        for j, c in enumerate(cols):
            ae, ic = r["area_est"][j], r["ic_area"][j]
            areas.append([c, r["area_mapa"][j], ae, r["se_area"][j], ic, ae - ic, ae + ic,
                          r["p_col"][j], ae - r["area_mapa"][j]])

        exact = [["Clase", "Exactitud de usuario", "IC usuario ±",
                  "Exactitud de productor", "IC productor ±", "Puntos (n_i)"]]
        for j, c in enumerate(cols):
            ua = r["UA"].get(c, float("nan"))
            sua = r["se_UA"].get(c, float("nan"))
            pa = r["PA"].get(c, float("nan"))
            spa = r["se_PA"].get(c, float("nan"))
            nin = r["ni"][filas.index(c)] if c in filas else 0
            exact.append([c, ua, r["z"] * sua, pa, r["z"] * spa, nin])
        exact.append(["Global", r["OA"], r["z"] * r["se_OA"], None, None, r["n_total"]])
        return conteos, prop, areas, exact

    def _reporte(self, r, nivel):
        conteos, prop, areas, exact = self._tablas(r, nivel)
        msg = arcpy.AddMessage
        msg("\nANÁLISIS DE EXACTITUD Y ESTIMACIÓN DE ÁREAS (Olofsson et al. 2014)")
        msg("Puntos analizados: {}   |   Área total: {:,.2f} ha   |   Nivel de confianza: {}"
            .format(r["n_total"], r["A"], nivel))

        def tabla(t, ancho=12, dec=4, primera=20):
            for k, fila in enumerate(t):
                celdas = []
                for m, v in enumerate(fila):
                    w = primera if m == 0 else ancho
                    if isinstance(v, str) or k == 0:
                        txt = str(v)[:w - 1]
                        celdas.append(txt.ljust(w) if m == 0 else txt.rjust(w))
                    elif isinstance(v, int):
                        celdas.append(str(v).rjust(w))
                    elif v is not None and abs(v) >= 100:
                        celdas.append("{:,.1f}".format(v).rjust(w))
                    else:
                        celdas.append(_fmt(v, dec).rjust(w))
                msg("".join(celdas))

        msg("\n1. Matriz de conteos (filas = mapa, columnas = referencia)")
        tabla(conteos, dec=4)
        msg("\n2. Matriz de proporciones de área estimadas (p_ij = W_i · n_ij / n_i)")
        tabla(prop, dec=4)
        msg("\n3. Áreas estimadas")
        msg("{:<22}{:>14}{:>16}{:>14}".format("Clase", "Área mapa", "Área estimada",
                                             "IC " + nivel))
        for f in areas[1:]:
            msg("{:<22}{:>14,.1f}{:>16,.1f}{:>14}".format(str(f[0])[:21], f[1], f[2],
                                                         "± {:,.1f}".format(f[4])))
        msg("\n4. Exactitudes")
        msg("{:<22}{:>20}{:>22}".format("Clase", "Usuario", "Productor"))
        for f in exact[1:-1]:
            msg("{:<22}{:>20}{:>22}".format(
                str(f[0])[:21],
                "-" if math.isnan(f[1]) else "{:.3f} ± {:.3f}".format(f[1], f[2]),
                "-" if math.isnan(f[3]) else "{:.3f} ± {:.3f}".format(f[3], f[4])))
        g = exact[-1]
        msg("Exactitud global: {:.3f} ± {:.3f}".format(g[1], g[2]))

    def _csv(self, r, ruta, nivel):
        conteos, prop, areas, exact = self._tablas(r, nivel)
        with open(ruta, "w", newline="", encoding="utf-8-sig") as f:
            wr = csv.writer(f, delimiter=";")
            for titulo, t, dec in (("MATRIZ DE CONTEOS", conteos, 6),
                                   ("MATRIZ DE PROPORCIONES DE ÁREA", prop, 6),
                                   ("ÁREAS ESTIMADAS", areas, 2),
                                   ("EXACTITUDES", exact, 4)):
                wr.writerow([titulo])
                for k, fila in enumerate(t):
                    wr.writerow([v if (k == 0 or isinstance(v, (str, int))) else
                                 _num_es(v, 2 if (v is not None and abs(v) >= 100) else dec)
                                 for v in fila])
                wr.writerow([])
            wr.writerow(["Nivel de confianza", nivel])
            wr.writerow(["Área total (ha)", _num_es(r["A"], 2)])
            wr.writerow(["Puntos analizados", r["n_total"]])

    def _excel(self, r, ruta, nivel):
        import openpyxl
        from openpyxl.styles import Font, PatternFill, Alignment
        conteos, prop, areas, exact = self._tablas(r, nivel)
        wb = openpyxl.Workbook()
        wb.remove(wb.active)
        cab = Font(bold=True)
        relleno = PatternFill("solid", fgColor="D9E2F3")
        for nombre, t, fmt in (("Matriz conteos", conteos, "0.0000"),
                               ("Matriz proporciones", prop, "0.0000"),
                               ("Áreas estimadas", areas, "#,##0.0"),
                               ("Exactitudes", exact, "0.000")):
            ws = wb.create_sheet(nombre)
            for fila in t:
                ws.append([None if (isinstance(v, float) and math.isnan(v)) else v for v in fila])
            for celda in ws[1]:
                celda.font, celda.fill = cab, relleno
                celda.alignment = Alignment(wrap_text=True, horizontal="center")
            for fila in ws.iter_rows(min_row=2):
                fila[0].font = cab
                for celda in fila[1:]:
                    if isinstance(celda.value, float):
                        celda.number_format = fmt
            ws.column_dimensions["A"].width = 24
            for col in range(2, len(t[0]) + 1):
                ws.column_dimensions[openpyxl.utils.get_column_letter(col)].width = 16
        ws = wb.create_sheet("Resumen", 0)
        ws.append(["Análisis de exactitud y estimación de áreas (Olofsson et al. 2014)"])
        ws["A1"].font = Font(bold=True, size=12)
        ws.append(["Puntos analizados", r["n_total"]])
        ws.append(["Área total (ha)", r["A"]])
        ws.append(["Nivel de confianza", nivel])
        ws.append(["Exactitud global", r["OA"]])
        ws.append(["IC exactitud global ±", r["z"] * r["se_OA"]])
        ws.column_dimensions["A"].width = 30
        ws.column_dimensions["B"].width = 18
        wb.save(ruta)
