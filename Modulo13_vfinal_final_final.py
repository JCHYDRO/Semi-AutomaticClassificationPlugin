# -*- coding: utf-8 -*-

"""
═══════════════════════════════════════════════════════════════════
MÓDULO 13: Análisis Topológico-Hidrológico Especializado de Red
VERSIÓN: 3.2.0_MULTILAYER_ORD (FASE 1 + FASE 2 + GRAFOS POR ORDEN)
AUTOR: Sistema Integrado M10-M13 + Análisis Multi-Capa
═══════════════════════════════════════════════════════════════════

HISTORIAL DE CAMBIOS:
v3.1.5_MULTILAYER (2024-XX-XX)
    ✓ FASE 1: Grafos funcionales M13E (subramas/sub-subramas)
    ✓ FASE 2: Análisis multi-capa pseudo-multiplex
    ✓ Identificación de super-críticos y frente Pareto
    ✓ Exportación GPKG con capas M13E_*

v3.2.0_MULTILAYER_ORD (2024-XX-XX) [ACTUAL]
    ✓ NUEVO: ID_SUBRAMA_ORD (subárboles jerárquicos por orden Strahler)
    ✓ NUEVO: Filtro por orden en pares funcionales (mismo orden solamente)
    ✓ NUEVO: Inter-subrama compara entre diferentes ID_SUBRAMA_ORD (OPCIÓN A)
    ✓ OPTIMIZACIÓN: Reducción 70-80% de pares inter-subrama
    ✓ Resolución de conflictos: asignación por orden máximo y distancia mínima
    ✓ Tiempo estimado: 9-12h → 1-3h

DESCRIPCIÓN:
    Análisis integrado que combina teoría de grafos con hidráulica
    especializada para identificar vulnerabilidades, cuellos de 
    botella hidráulicos, y priorizar intervenciones.
    
    FUNCIONALIDAD FASE 1:
    ✓ Análisis de grafos funcionales por atributo (M13E)
    ✓ Etiquetado jerárquico: subramas, sub-subramas, subramas-por-orden
    ✓ Conexiones intra-subsub (dentro de sub-subrama)
    ✓ Conexiones inter-subrama (entre subramas diferentes, mismo orden)
    
    FUNCIONALIDAD FASE 2:
    ✓ Análisis multi-capa (pseudo-multiplex simplificado)
    ✓ Identificación de nodos SUPER-CRÍTICOS
    ✓ Centralidad multiplex geométrica
    ✓ Rankings por capa normalizado
    ✓ Frente de Pareto para decisiones multi-criterio

ENFOQUE CLAVE:
    ✓ Pesos de aristas por RIESGO (no solo distancia)
    ✓ Betweenness de RIESGO (caminos críticos, versión por componente)
    ✓ Cuellos de botella HIDRÁULICOS (topo + hidráulica)
    ✓ Propagación TEMPORAL de desbordamientos
    ✓ Análisis de SINCRONÍA de respuesta
    ✓ Priorización OPERACIONAL para intervenciones
    ✓ Capas funcionales M13E_* en GPKG (aristas/pares por afinidad)
    ✓ NUEVO: Scores multi-capa y super-críticos
    ✓ NUEVO: Grafos jerárquicos por orden de Strahler

INPUT: 
    - GPKG del M12 con 48+ campos calculados
    - Campos requeridos: link_id, downstream, order, CVE_SUBCUE, ID_RAMA
    
OUTPUT:
    - Mapa de priorización para intervenciones
    - Tabla TOP 50 segmentos críticos
    - Análisis de cuellos hidráulicos
    - Grupos sincrónicos peligrosos
    - Hotspots espaciales por subcuenca
    - Resumen ejecutivo accionable
    - GML del grafo
    - GPKG con capas M13E_* (incluye análisis multi-capa)
    - Tabla de nodos SUPER-CRÍTICOS
    - Métricas multiplex por nodo
    - NUEVO: Capa M13E_Nodos_PuntoMedio con ID_SUBRAMA_ORD
"""
from __future__ import annotations
import os
import sys
import time
import warnings
from pathlib import Path
from collections import Counter, defaultdict, deque
import json
import re
from typing import Optional, Dict, Tuple, Any

warnings.filterwarnings('ignore')

import numpy as np
import pandas as pd
import geopandas as gpd
import networkx as nx
from shapely.geometry import Point, LineString
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns

# ═══════════════════════════════════════════════════════════════════
# CONFIGURACIÓN GLOBAL
# ═══════════════════════════════════════════════════════════════════

# RUTAS (AJUSTAR SI ES NECESARIO)
GPKG_INPUT = r"C:\Users\ADMIN\OneDrive\Escritorio\Tesis\Qgis\D8\T2_Procces_TauDEM\TXT\RA_QA_BFSG_67_GRPS_M12_Criticidad_ENRICHED_v2_4.gpkg"
LAYER_INPUT = "M12_Criticidad_ENRICHED_v2_4"
OUTPUT_DIR = r"C:\Users\ADMIN\OneDrive\Escritorio\Tesis\Qgis\D8\T2_Procces_TauDEM\TXT\M13_Resultados"

# PARÁMETROS DE ANÁLISIS
UMBRALES = {
    'FS_CRITICO': 1.0,
    'FS_ALTO': 1.2,
    'RATIO_CRITICO': 1.5,
    'BETW_CUELLO': 0.5,
    'SYNC_WINDOW': 0.5,  # horas
    'HOTSPOT_DENSITY': 30  # % de segmentos críticos
}

# PESOS PARA SCORE COMPUESTO
PESOS_SCORE = {
    'W_TOPO': 0.20,
    'W_RIESGO': 0.20,
    'W_FS': 0.30,
    'W_RATIO': 0.20,
    'W_OVERTOP': 0.10
}

# PESOS PARA ANÁLISIS MULTI-CAPA (FASE 2)
PESOS_MULTILAYER = {
    'W_L1_FLOW': 0.50,      # Peso capa estructural (flujo)
    'W_L2_SYNC': 0.30,      # Peso capa sincronía temporal
    'W_L3_HYDRO': 0.20,     # Peso capa afinidad hidráulica
    'THRESHOLD_SUPERCRIT': 0.80  # Percentil para super-crítico
}

# COLORES
COLORES_PRIORIDAD = {
    'CRÍTICA': '#8B0000',      # darkred
    'MUY ALTA': '#FF4500',     # orangered
    'ALTA': '#FFA500',         # orange
    'MEDIA': '#FFD700',        # gold
    'BAJA': '#90EE90'          # lightgreen
}

VERSION = "3.2.0_MULTILAYER_ORD"
CRS = "EPSG:32611"

# ventanas y límites para grafos funcionales
WIN_TC   = 0.50     # horas (±)
WIN_Q    = 5.0      # m3/s (±)
WIN_S    = 0.001    # m/m (±)
WIN_A    = 1e6      # m2  (±, = 1 km²)
WIN_WBF  = 1.0      # m (±)
WIN_DBF  = 0.2      # m (±)

K_MAX_NEI    = 10     # k vecinos funcionales por nodo (cap)
AFFINITY_MIN = 0.50   # umbral mínimo de similitud
MAX_PATH_SOLID = 5    # tramos para trazo sólido

ID_RAMA_COL = "ID_RAMA"
ID_COL      = "link_id"
DOWN_COL    = "downstream"

# compatibilidad mínima
EPS  = 1e-9
SEED = 1729
if isinstance(UMBRALES, dict) and "FS_MODERADO" not in UMBRALES:
    UMBRALES["FS_MODERADO"] = UMBRALES.get("FS_ALTO", 1.2)

# ═══════════════════════════════════════════════════════════════════
# UTILIDADES
# ═══════════════════════════════════════════════════════════════════

def log(msg, nivel='INFO'):
    """Logger simple con timestamp"""
    timestamp = time.strftime('%H:%M:%S')
    prefijo = {
        'INFO': '✓',
        'WARN': '⚠',
        'ERROR': '✗',
        'START': '▶'
    }.get(nivel, '•')
    print(f"[{timestamp}] {prefijo} {msg}")


def crear_estructura_carpetas():
    """Crea estructura de carpetas para outputs"""
    base = Path(OUTPUT_DIR)
    carpetas = {
        'raiz': base,
        'tablas': base / 'tablas',
        'graficas': base / 'graficas',
        'grafos': base / 'grafos'
    }
    
    for carpeta in carpetas.values():
        carpeta.mkdir(parents=True, exist_ok=True)
    
    log(f"Estructura de carpetas creada en: {base}")
    return carpetas


def normalizar_serie(serie):
    """Normaliza serie a rango [0, 1]"""
    min_val = serie.min()
    max_val = serie.max()
    if max_val == min_val:
        return pd.Series(0.5, index=serie.index)
    return (serie - min_val) / (max_val - min_val)


# ═══════════════════════════════════════════════════════════════════
# FUNCIONES FASE 1: GRAFOS FUNCIONALES (M13E)
# ═══════════════════════════════════════════════════════════════════

def parse_id_rama(s: str):
    if not isinstance(s, str): return ("UNK", -1)
    m = re.search(r'^([A-Za-z0-9]+)_AF_(\d+)$', s.strip())
    return (m.group(1), int(m.group(2))) if m else ("UNK", -1)


def build_flow_graph(gdf):
    """Construye grafo dirigido de flujo simple"""
    G = nx.DiGraph()
    for _, r in gdf.iterrows():
        try:
            u = int(r[ID_COL])
        except Exception:
            continue
        G.add_node(u, **{k: r[k] for k in gdf.columns if k != "geometry"})
    for _, r in gdf.iterrows():
        try:
            u = int(r[ID_COL]); v = r[DOWN_COL]
        except Exception:
            continue
        if pd.notna(v):
            try:
                v = int(v)
            except Exception:
                v = None
            if v is not None and v != -1:
                G.add_edge(u, v)
    return G


def label_subbranches(gdf):
    """
    Etiqueta subramas y sub-subramas.
    v3.2.0: Ahora incluye ID_SUBRAMA_ORD (subárboles por orden)
    """
    G = build_flow_graph(gdf)
    preds = {n: list(G.predecessors(n)) for n in G.nodes()}
    succ  = {n: (list(G.successors(n))[0] if G.out_degree(n)==1 else None) for n in G.nodes()}
    rama_key = {n: parse_id_rama(G.nodes[n].get(ID_RAMA_COL, "")) for n in G.nodes()}

    ID_SR, ID_SSR = {}, {}
    nodos_por_rama = defaultdict(list)
    for n,k in rama_key.items(): nodos_por_rama[k].append(n)

    # SUBRAMA (código original sin cambios)
    for key in sorted(nodos_por_rama.keys()):
        cuenca, idx = key; base = f"{cuenca}_AF_{idx:03d}"
        nn = set(nodos_por_rama[key])
        conflu = [n for n in nn if len([p for p in preds[n] if p in nn]) >= 2]
        sr_counter = 0
        for c in conflu:
            tribs = sorted([p for p in preds[c] if p in nn])
            for t in tribs:
                sr_counter += 1
                sr_id = f"{base}_SR_{sr_counter:03d}"
                q = deque([t])
                while q:
                    u = q.popleft()
                    if u in ID_SR: continue
                    v, ok, steps = u, False, 0
                    while v is not None and steps<=100000:
                        if v==c: ok=True; break
                        v = succ[v]; steps += 1
                    if not ok: continue
                    ID_SR[u] = sr_id
                    for p in preds[u]:
                        if p in nn: q.append(p)
        sr_zero = f"{base}_SR_000"
        for u in nn:
            if u not in ID_SR: ID_SR[u] = sr_zero

    gdf = gdf.copy()
    gdf["ID_SUBRAMA"] = gdf[ID_COL].map(ID_SR)

    # ═══════════════════════════════════════════════════════════════════
    # NUEVO v3.2.0: ID_SUBRAMA_ORD (subárboles jerárquicos por orden)
    # ═══════════════════════════════════════════════════════════════════
    try:
        gdf = label_subrama_por_orden(gdf)
        log("  ✓ ID_SUBRAMA_ORD generado correctamente")
    except Exception as e:
        log(f"⚠ ID_SUBRAMA_ORD no generado: {e}", 'WARN')
        gdf['ID_SUBRAMA_ORD'] = None
    # ═══════════════════════════════════════════════════════════════════

    # SUBSUBRAMA (código original sin cambios)
    nodos_por_sr = defaultdict(list)
    for n,sr in ID_SR.items(): nodos_por_sr[sr].append(n)

    for sr in sorted(nodos_por_sr.keys()):
        ssr_counter = 0
        nn = set(nodos_por_sr[sr])
        conflu = [n for n in nn if len([p for p in preds[n] if p in nn]) >= 2]
        for c in conflu:
            tribs = sorted([p for p in preds[c] if p in nn])
            for t in tribs:
                ssr_counter += 1
                ssr_id = f"{sr}_SSR_{ssr_counter:03d}"
                q = deque([t])
                while q:
                    u = q.popleft()
                    if u in ID_SSR: continue
                    v, ok, steps = u, False, 0
                    while v is not None and steps<=100000:
                        if v==c: ok=True; break
                        v = succ[v]; steps += 1
                    if not ok: continue
                    ID_SSR[u] = ssr_id
                    for p in preds[u]:
                        if p in nn: q.append(p)
        ssr_zero = f"{sr}_SSR_000"
        for u in nn:
            if u not in ID_SSR: ID_SSR[u] = ssr_zero

    gdf["ID_SUBSUBRAMA"] = gdf[ID_COL].map(ID_SSR)
    return gdf


def add_midpoints(gdf):
    """Añade coordenadas del punto medio"""
    mids = gdf.geometry.interpolate(0.5, normalized=True)
    gdf = gdf.copy()
    gdf["x"] = mids.x
    gdf["y"] = mids.y
    return gdf


# ═══════════════════════════════════════════════════════════════════
# NUEVA FUNCIÓN v3.2.0: SUBÁRBOLES JERÁRQUICOS POR ORDEN (BLOQUE A)
# ═══════════════════════════════════════════════════════════════════

def label_subrama_por_orden(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Crea ID_SUBRAMA_ORD: subárboles jerárquicos por orden k.
    
    NUEVA FUNCIONALIDAD v3.2.0:
    ---------------------------
    Regla: para cada (CVE_SUBCUE, ID_RAMA) y orden k, define troncos_k (order==k)
    que no tienen sucesor de orden>k dentro del grupo, e incluye todos los nodos
    aguas arriba con order<=k que drenan a ese tronco.
    
    Resolución de conflictos:
    - Si un nodo puede pertenecer a dos troncos_k diferentes:
      1. Prioridad a mayor k
      2. Si k empata, asigna al tronco más cercano (distancia BFS mínima)
    
    Ejemplo:
    --------
    Orden 3: agrupa nodo de orden 3 + todos sus tributarios (orden 2,1)
    Orden 4: agrupa nodo de orden 4 + todos sus tributarios (orden 3,2,1)
    
    Parámetros:
    -----------
    gdf : GeoDataFrame con columnas [link_id, downstream, order, CVE_SUBCUE, ID_RAMA]
    
    Retorna:
    --------
    gdf : GeoDataFrame con nueva columna ID_SUBRAMA_ORD
    """
    if 'order' not in gdf.columns:
        log("⚠ Columna 'order' no encontrada, ID_SUBRAMA_ORD = None", 'WARN')
        gdf = gdf.copy()
        gdf['ID_SUBRAMA_ORD'] = None
        return gdf

    G = build_flow_graph(gdf)  # ya ignora downstream -1/-None para aristas
    preds = {n: list(G.predecessors(n)) for n in G.nodes()}
    succ  = {}
    for n in G.nodes():
        try:
            # un solo sucesor o None
            s = next(iter(G.successors(n)), None)
        except StopIteration:
            s = None
        succ[n] = s

    idx = gdf.set_index(ID_COL)
    
    def _ord(n):
        try:
            return int(idx.loc[n, 'order'])
        except Exception:
            return None
    
    def _grp(n):
        try:
            r = idx.loc[n, 'ID_RAMA']
            c = idx.loc[n, 'CVE_SUBCUE']
            return (c, r)
        except Exception:
            return (None, None)

    # Mapa acumulado: por nodo, mejor (k, dist, etiqueta)
    best = {}  # node -> (k, dist_to_trunk, etiqueta)

    # Procesar por grupo (CVE_SUBCUE, ID_RAMA)
    for (cve, rama), df_gr in gdf.groupby(['CVE_SUBCUE','ID_RAMA'], dropna=False):
        N = set(df_gr[ID_COL].dropna().astype(int).tolist())
        # órdenes válidos
        orders = sorted(set([o for o in df_gr['order'] if pd.notna(o)]))
        
        for k in orders:
            # candidatos de orden k
            cand_k = [n for n in N if _ord(n) == k]
            if not cand_k:
                continue
            
            # troncos_k: sin sucesor de orden>k dentro del grupo
            troncos_k = []
            for n in cand_k:
                s = succ.get(n, None)
                if (s is None) or (s not in N):
                    troncos_k.append(n)
                else:
                    os = _ord(s)
                    if (os is None) or (os <= k):
                        troncos_k.append(n)
                    # si os>k y está en N, no es tronco_k

            if not troncos_k:
                continue

            # Para cada tronco, BFS aguas arriba limitado a order<=k
            counter = 0
            for t in troncos_k:
                counter += 1
                etiqueta = f"{rama}_ORD{k:02d}_{counter:03d}"
                
                # BFS con distancias
                q = deque()
                q.append((t, 0))
                visited = {}
                
                while q:
                    u, d = q.popleft()
                    if u in visited:
                        # conservamos la distancia mínima
                        if d >= visited[u]:
                            continue
                    visited[u] = d
                    
                    # predecesores válidos dentro del grupo y order<=k
                    for p in preds.get(u, []):
                        if p in N:
                            op = _ord(p)
                            if (op is not None) and (op <= k):
                                q.append((p, d+1))
                
                # Consolidar en 'best' con resolución de conflictos:
                # preferimos mayor k; si k empata, menor distancia al tronco.
                for u, dist_u in visited.items():
                    prev = best.get(u, None)
                    if prev is None:
                        best[u] = (k, dist_u, etiqueta)
                    else:
                        pk, pdist, petq = prev
                        if k > pk or (k == pk and dist_u < pdist):
                            best[u] = (k, dist_u, etiqueta)

    # Materializar etiquetas en gdf
    out = []
    for lid in gdf[ID_COL]:
        try:
            lid = int(lid)
        except Exception:
            out.append(None)
            continue
        
        b = best.get(lid, None)
        if b is None:
            # etiqueta por defecto estable
            rama = idx.loc[lid, 'ID_RAMA'] if lid in idx.index else None
            out.append(f"{rama}_ORD00_000" if rama is not None else None)
        else:
            out.append(b[2])

    gdf = gdf.copy()
    gdf['ID_SUBRAMA_ORD'] = out
    return gdf

# ═══════════════════════════════════════════════════════════════════
# FUNCIONES AUXILIARES PARA GRAFOS FUNCIONALES
# ═══════════════════════════════════════════════════════════════════

def bfs_path_len_leq5(G_flow, u, v, dmax=MAX_PATH_SOLID):
    """BFS para calcular longitud de camino (optimizado con límite)"""
    if u==v: return 0
    visited = set([u])
    q = deque([(u,0)])
    while q:
        n, d = q.popleft()
        if d >= dmax: continue
        for w in G_flow.successors(n):
            if w==v: return d+1
            if w not in visited:
                visited.add(w)
                q.append((w,d+1))
    return None


def _affinity(delta, window):
    """Calcula afinidad normalizada"""
    a = 1.0 - min(abs(delta)/max(window,1e-9), 1.0)
    return a


def _rows_edges_from_pairs(gdf, pairs, attr_name, scope, G_flow):
    """Genera filas de aristas funcionales desde pares"""
    meta = gdf.set_index(ID_COL)[["x","y","CVE_SUBCUE","ID_SUBRAMA","ID_SUBSUBRAMA"]].to_dict("index")
    rows = []
    for u,v,delta,window in pairs:
        a = _affinity(delta, window)
        if a < AFFINITY_MIN: continue
        pl = bfs_path_len_leq5(G_flow, u, v, MAX_PATH_SOLID)
        style = "solid" if (pl is not None and pl <= MAX_PATH_SOLID) else "dashed"
        x_o, y_o = meta[u]["x"], meta[u]["y"]
        x_d, y_d = meta[v]["x"], meta[v]["y"]
        rows.append({
            "edge_type": f"attr_{attr_name}" if attr_name!="Tc_h_accumulated" else "sync_tc",
            "attr_name": attr_name,
            "delta_attr": float(delta),
            "affinity": float(a),
            "scope": scope,
            "path_len_flow": (int(pl) if pl is not None else None),
            "line_style": style,
            "weight_func": float(a * (1.0/(1.0 + (pl if pl is not None else 999)))),
            "link_origen": int(u),
            "link_destino": int(v),
            "CVE_SUBCUE_o": meta[u]["CVE_SUBCUE"],
            "CVE_SUBCUE_d": meta[v]["CVE_SUBCUE"],
            "ID_SUBRAMA_o": meta[u]["ID_SUBRAMA"],
            "ID_SUBRAMA_d": meta[v]["ID_SUBRAMA"],
            "ID_SUBSUB_o": meta[u]["ID_SUBSUBRAMA"],
            "ID_SUBSUB_d": meta[v]["ID_SUBSUBRAMA"],
            "x_o": float(x_o), "y_o": float(y_o),
            "x_d": float(x_d), "y_d": float(y_d),
            "geometry": LineString([(x_o,y_o),(x_d,y_d)])
        })
    return rows


def _pairs_windowed(df_attr, col_attr, window, kmax=K_MAX_NEI):
    """
    Genera pares con ventana deslizante (two-pointer)
    VERSIÓN ORIGINAL: sin filtro por orden
    """
    df_attr = df_attr.dropna(subset=[col_attr]).sort_values(col_attr)
    arr = df_attr[[ID_COL, col_attr]].to_numpy()
    n = len(arr); j = 0
    out_pairs = []
    bucket = defaultdict(list)
    for i in range(n):
        while j < n and (arr[j][1] - arr[i][1]) <= window:
            j += 1
        for k in range(i+1, j):
            u, au = int(arr[i][0]), float(arr[i][1])
            v, av = int(arr[k][0]), float(arr[k][1])
            delta = abs(av-au)
            if len(bucket[u]) < kmax:
                bucket[u].append((v, delta))
            if len(bucket[v]) < kmax:
                bucket[v].append((u, delta))
    seen = set()
    for u, lst in bucket.items():
        lst = sorted(lst, key=lambda x: x[1])[:kmax]
        for v, delta in lst:
            key = (min(u,v), max(u,v))
            if key in seen: continue
            seen.add(key)
            out_pairs.append((u,v,delta,window))
    return out_pairs


# ═══════════════════════════════════════════════════════════════════
# NUEVA FUNCIÓN v3.2.0: PARES FILTRADOS POR ORDEN (BLOQUE C)
# ═══════════════════════════════════════════════════════════════════

def _pairs_windowed_filtered_by_order(df_attr, col_attr, window, order_map, kmax=K_MAX_NEI):
    """
    NUEVA v3.2.0: Igual que _pairs_windowed pero solo genera pares entre nodos del mismo orden.
    
    Filtro clave:
    -------------
    Solo crea pares (u, v) donde order[u] == order[v]
    
    Esto garantiza:
    - Orden 3 solo se conecta con orden 3
    - Orden 2 solo se conecta con orden 2
    - etc.
    
    Parámetros:
    -----------
    df_attr : DataFrame con [link_id, col_attr]
    col_attr : nombre de columna para calcular afinidad
    window : ventana de tolerancia
    order_map : diccionario {link_id: order}
    kmax : máximo k vecinos por nodo
    
    Retorna:
    --------
    Lista de tuplas (u, v, delta, window)
    """
    df_attr = df_attr.dropna(subset=[col_attr]).copy()
    if df_attr.empty:
        return []
    
    df_attr['_order'] = df_attr[ID_COL].map(order_map)
    df_attr = df_attr.dropna(subset=['_order'])
    if df_attr.empty:
        return []

    df_attr = df_attr.sort_values(col_attr)
    arr = df_attr[[ID_COL, col_attr, '_order']].to_numpy()
    n = len(arr); j = 0
    bucket = defaultdict(list)
    
    for i in range(n):
        while j < n and (arr[j][1] - arr[i][1]) <= window:
            j += 1
        for k in range(i+1, j):
            u, au, ou = int(arr[i][0]), float(arr[i][1]), int(arr[i][2])
            v, av, ov = int(arr[k][0]), float(arr[k][1]), int(arr[k][2])
            
            # ═══ FILTRO CLAVE: solo mismo orden ═══
            if ou != ov:
                continue
            # ═══════════════════════════════════════
            
            dlt = abs(av - au)
            if len(bucket[u]) < kmax: 
                bucket[u].append((v, dlt))
            if len(bucket[v]) < kmax: 
                bucket[v].append((u, dlt))
    
    seen = set()
    out = []
    for u, lst in bucket.items():
        lst = sorted(lst, key=lambda x: x[1])[:kmax]
        for v, d in lst:
            key = (min(u,v), max(u,v))
            if key in seen: 
                continue
            seen.add(key)
            out.append((u,v,d,window))
    
    return out


# ═══════════════════════════════════════════════════════════════════
# FUNCIÓN MODIFICADA v3.2.0: BUILD_ATTR_EDGES (BLOQUE D)
# ═══════════════════════════════════════════════════════════════════

def build_attr_edges(gdf, G_flow, group_col, attr_name, window, scope):
    """
    Construye aristas por atributo (intra-subsub o inter-subrama)
    
    MODIFICACIONES v3.2.0:
    ----------------------
    1. Usa _pairs_windowed_filtered_by_order para filtrar por orden
    2. En inter-subrama:
       - Agrupa por (CVE_SUBCUE, order) primero
       - Solo crea pares entre diferentes ID_SUBRAMA_ORD (evita intra)
       - Garantiza OPCIÓN A: orden 3 de rama A ↔ orden 3 de rama B
    
    Parámetros:
    -----------
    gdf : GeoDataFrame completo
    G_flow : Grafo de flujo
    group_col : Columna para agrupar (usado en intra_subsub)
    attr_name : Nombre del atributo para calcular afinidad
    window : Ventana de tolerancia
    scope : 'intra_subsub' o 'inter_subrama'
    
    Retorna:
    --------
    Lista de diccionarios con aristas
    """
    rows = []
    
    # Crear mapa de órdenes (NUEVO v3.2.0)
    order_map = gdf.set_index(ID_COL)['order'].to_dict() if 'order' in gdf.columns else {}
    
    if scope == "intra_subsub":
        # ═══ INTRA-SUBSUB: filtrado por orden ═══
        for g, df_g in gdf.groupby(group_col):
            pairs = _pairs_windowed_filtered_by_order(
                df_g[[ID_COL, attr_name]], 
                attr_name, 
                window,
                order_map
            )
            rows += _rows_edges_from_pairs(gdf, pairs, attr_name, scope, G_flow)

    elif scope == "inter_subrama":
        # ═══ INTER-SUBRAMA: agrupar por subcuenca y orden ═══
        # NUEVO v3.2.0: Doble filtro (orden + diferente ID_SUBRAMA_ORD)
        
        have_srk = 'ID_SUBRAMA_ORD' in gdf.columns
        
        for cve, df_sub in gdf.groupby('CVE_SUBCUE', dropna=False):
            # Preparar DataFrame con columnas necesarias
            cols_needed = [ID_COL, attr_name, 'order']
            if have_srk:
                cols_needed.append('ID_SUBRAMA_ORD')
            
            df_sub = df_sub[cols_needed].dropna(subset=[attr_name, 'order'])
            if df_sub.empty: 
                continue
            
            # Agrupar por orden dentro de la subcuenca
            for ok, df_ord in df_sub.groupby('order'):
                if len(df_ord) < 2:
                    continue
                
                # Ordenar por atributo para two-pointer
                df_ord = df_ord.sort_values(attr_name)
                
                # Preparar array con o sin ID_SUBRAMA_ORD
                if have_srk:
                    arr = df_ord[[ID_COL, attr_name, 'ID_SUBRAMA_ORD']].to_numpy()
                else:
                    arr = df_ord[[ID_COL, attr_name]].to_numpy()
                
                n = len(arr)
                j = 0
                bucket = defaultdict(list)
                seen = set()
                pairs = []
                
                # Two-pointer para ventana deslizante
                for i in range(n):
                    while j < n and (arr[j][1] - arr[i][1]) <= window:
                        j += 1
                    
                    for k in range(i+1, j):
                        u = int(arr[i][0])
                        au = float(arr[i][1])
                        v = int(arr[k][0])
                        av = float(arr[k][1])
                        
                        # ═══ FILTRO NUEVO v3.2.0: evitar intra-misma subrama_orden ═══
                        if have_srk:
                            su = arr[i][2]
                            sv = arr[k][2]
                            if su == sv:  # mismo ID_SUBRAMA_ORD → skip
                                continue
                        # ═══════════════════════════════════════════════════════════════
                        
                        dlt = abs(av - au)
                        if len(bucket[u]) < K_MAX_NEI: 
                            bucket[u].append((v, dlt))
                        if len(bucket[v]) < K_MAX_NEI: 
                            bucket[v].append((u, dlt))
                
                # Consolidar pares únicos
                for u, lst in bucket.items():
                    lst = sorted(lst, key=lambda x: x[1])[:K_MAX_NEI]
                    for v, d in lst:
                        key = (min(u,v), max(u,v))
                        if key in seen: 
                            continue
                        seen.add(key)
                        pairs.append((u,v,d,window))
                
                rows += _rows_edges_from_pairs(gdf, pairs, attr_name, scope, G_flow)
    
    return rows


# ═══════════════════════════════════════════════════════════════════
# CONSTRUCCIÓN DE CAPAS FUNCIONALES
# ═══════════════════════════════════════════════════════════════════

VENTANAS_ATTR = {
    "Tc_h_accumulated": WIN_TC,
    "Q_out_m3s_topo_1h_accumulated": WIN_Q,
    "S_mmm": WIN_S,
    "A_topo_up_m2": WIN_A,
    "Wbf_m": WIN_WBF,
    "Dbf_m": WIN_DBF
}


def build_functional_layers(gdf, G_flow):
    """
    Construye capas funcionales por atributo
    
    NOTA v3.2.0: 
    - group_col para inter-subrama se pasa como None
    - El filtro real lo hace build_attr_edges internamente
    """
    log("Construyendo capas funcionales por atributo...", 'START')
    capas = {}
    
    # Sincronía Tc
    rows_tc_intra = build_attr_edges(gdf, G_flow, "ID_SUBSUBRAMA", "Tc_h_accumulated", VENTANAS_ATTR["Tc_h_accumulated"], "intra_subsub")
    rows_tc_inter = build_attr_edges(gdf, G_flow, None, "Tc_h_accumulated", VENTANAS_ATTR["Tc_h_accumulated"], "inter_subrama")
    capas["SyncTc_IntraSubSub"]  = gpd.GeoDataFrame(rows_tc_intra, crs=CRS) if rows_tc_intra else gpd.GeoDataFrame(columns=["geometry"], crs=CRS)
    capas["SyncTc_InterSubrama"] = gpd.GeoDataFrame(rows_tc_inter, crs=CRS) if rows_tc_inter else gpd.GeoDataFrame(columns=["geometry"], crs=CRS)
    
    # Otros atributos
    for attr in ["Q_out_m3s_topo_1h_accumulated","S_mmm","A_topo_up_m2","Wbf_m","Dbf_m"]:
        win = VENTANAS_ATTR[attr]
        rows_intra = build_attr_edges(gdf, G_flow, "ID_SUBSUBRAMA", attr, win, "intra_subsub")
        rows_inter = build_attr_edges(gdf, G_flow, None, attr, win, "inter_subrama")
        capas[f"attr_{attr}_IntraSubSub"]  = gpd.GeoDataFrame(rows_intra, crs=CRS) if rows_intra else gpd.GeoDataFrame(columns=["geometry"], crs=CRS)
        capas[f"attr_{attr}_InterSubrama"] = gpd.GeoDataFrame(rows_inter, crs=CRS) if rows_inter else gpd.GeoDataFrame(columns=["geometry"], crs=CRS)
    
    log(f"  ✓ {len(capas)} capas funcionales creadas")
    return capas


def export_flow_and_functional_layers(gdf, G_flow, capas_func, gpkg_path):
    """
    Exporta capas de flujo y funcionales a GPKG
    
    MODIFICACIÓN v3.2.0 (BLOQUE F):
    - Añade ID_SUBRAMA_ORD y order a la capa de nodos
    """
    log("Exportando capas funcionales a GPKG...", 'START')
    
    # Aristas de flujo
    geom_map = gdf.set_index(ID_COL)["geometry"].to_dict()
    flow_rows = []
    for u,v in G_flow.edges():
        flow_rows.append({
            "link_origen": int(u),
            "link_destino": int(v),
            "edge_type": "flow",
            "geometry": geom_map.get(u)
        })
    gdf_flow = gpd.GeoDataFrame(flow_rows, crs=CRS)
    gdf_flow.to_file(gpkg_path, layer="M13E_Aristas_Flow", driver="GPKG")
    log(f"  ✓ M13E_Aristas_Flow: {len(gdf_flow)} aristas")

    # Nodos (MODIFICADO v3.2.0)
    nodes_rows = []
    node_idx = gdf.set_index(ID_COL)
    for n in G_flow.nodes():
        d = node_idx.loc[n]
        nodes_rows.append({
            "link_id": int(n),
            "CVE_SUBCUE": d.get("CVE_SUBCUE"),
            "ID_SUBRAMA": d.get("ID_SUBRAMA"),
            "ID_SUBRAMA_ORD": d.get("ID_SUBRAMA_ORD"),  # ═══ NUEVO v3.2.0 ═══
            "ID_SUBSUBRAMA": d.get("ID_SUBSUBRAMA"),
            "order": d.get("order"),  # ═══ NUEVO v3.2.0 ═══
            "x": float(d["x"]), "y": float(d["y"]),
            "geometry": Point(d["x"], d["y"])
        })
    gdf_nodes = gpd.GeoDataFrame(nodes_rows, crs=CRS)
    gdf_nodes.to_file(gpkg_path, layer="M13E_Nodos_PuntoMedio", driver="GPKG")
    log(f"  ✓ M13E_Nodos_PuntoMedio: {len(gdf_nodes)} nodos")

    # Capas funcionales — PARCHE B: exportación separada por orden
    # Si la capa ya trae order_pair, se usa. Si no, se infiere desde gdf.
    order_map = gdf.set_index(ID_COL)['order'].to_dict() if 'order' in gdf.columns else {}

    def _ensure_order_pair(df_layer: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
        if df_layer is None or len(df_layer) == 0:
            return df_layer
        need_order_o = ('order_o' not in df_layer.columns)
        need_order_d = ('order_d' not in df_layer.columns)
        need_pair    = ('order_pair' not in df_layer.columns)

        if need_order_o or need_order_d or need_pair:
            df_layer = df_layer.copy()
            if need_order_o and 'link_origen' in df_layer.columns:
                df_layer['order_o'] = df_layer['link_origen'].map(order_map)
            if need_order_d and 'link_destino' in df_layer.columns:
                df_layer['order_d'] = df_layer['link_destino'].map(order_map)
            if need_pair:
                if 'order_o' in df_layer.columns and 'order_d' in df_layer.columns:
                    df_layer['order_pair'] = np.where(
                        (df_layer['order_o'].notna()) &
                        (df_layer['order_d'].notna()) &
                        (df_layer['order_o'] == df_layer['order_d']),
                        df_layer['order_o'],
                        np.nan
                    )
                else:
                    df_layer['order_pair'] = np.nan
        return df_layer

    for layer, gdf_layer in capas_func.items():
        if gdf_layer is None or len(gdf_layer) == 0:
            continue

        layer_name_base = f"M13E_{layer}"
        gdf_layer = _ensure_order_pair(gdf_layer)

        if 'order_pair' in gdf_layer.columns and gdf_layer['order_pair'].notna().any():
            for k_ord, df_ord in gdf_layer.groupby(gdf_layer['order_pair']):
                if pd.isna(k_ord):
                    continue
                lname = f"{layer_name_base}_Ord{int(k_ord):02d}"
                df_ord.to_file(gpkg_path, layer=lname, driver="GPKG")
                log(f"  ✓ {lname}: {len(df_ord)} aristas")
        else:
            gdf_layer.to_file(gpkg_path, layer=layer_name_base, driver="GPKG")
            log(f"  ✓ {layer_name_base}: {len(gdf_layer)} aristas")


# ═══════════════════════════════════════════════════════════════════
# FUNCIONES FASE 2: ANÁLISIS MULTI-CAPA (PSEUDO-MULTIPLEX)
# ═══════════════════════════════════════════════════════════════════

def normalize_to_rank(centrality_dict, all_nodes):
    """
    Normaliza centralidades a percentiles [0,1]
    
    Parámetros:
    -----------
    centrality_dict : dict con {node_id: centrality_value}
    all_nodes : set con todos los nodos de la red
    
    Retorna:
    --------
    dict : {node_id: rank_percentil} donde rank ∈ [0,1]
    """
    values = np.array([centrality_dict.get(n, 0) for n in all_nodes])
    if values.max() == 0:
        return {n: 0.0 for n in all_nodes}
    
    # Calcular percentiles
    ranks = values.argsort().argsort() / max(len(values) - 1, 1)
    return dict(zip(all_nodes, ranks))


def compute_geometric_mean(r1, r2, r3, w1=0.5, w2=0.3, w3=0.2):
    """
    Calcula media geométrica ponderada de centralidades
    
    Fórmula: (r1^w1 * r2^w2 * r3^w3)^(1/(w1+w2+w3))
    
    Ventaja sobre media aritmética: penaliza nodos que son críticos
    solo en una dimensión pero no en las demás.
    """
    if r1 * r2 * r3 == 0:
        return 0.0
    
    w_sum = w1 + w2 + w3
    product = (r1 ** w1) * (r2 ** w2) * (r3 ** w3)
    return product ** (1.0 / w_sum)


def build_layer_graphs_from_capas(capas_func):
    """
    Construye grafos NetworkX desde las capas funcionales exportadas
    
    Retorna:
    --------
    dict : {'L2_sync': G_sync, 'L3_hydro': G_hydro, ...}
    """
    log("Construyendo grafos por capa desde capas funcionales...", 'START')
    
    layer_graphs = {}
    
    # L2: Sincronía temporal (Tc)
    df_sync_intra = capas_func.get('SyncTc_IntraSubSub')
    df_sync_inter = capas_func.get('SyncTc_InterSubrama')
    df_sync = pd.concat([df_sync_intra, df_sync_inter])
    if df_sync is not None and len(df_sync) > 0:
        G_sync = nx.from_pandas_edgelist(
            df_sync,
            source='link_origen',
            target='link_destino',
            edge_attr='affinity',
            create_using=nx.Graph()
        )
        layer_graphs['L2_sync'] = G_sync
        log(f"  ✓ L2_sync: {G_sync.number_of_nodes()} nodos, {G_sync.number_of_edges()} aristas")
    
    # L3: Afinidad hidráulica (Q)
    df_hydro = capas_func.get('attr_Q_out_m3s_topo_1h_accumulated_IntraSubSub')
    if df_hydro is not None and len(df_hydro) > 0:
        G_hydro = nx.from_pandas_edgelist(
            df_hydro,
            source='link_origen',
            target='link_destino',
            edge_attr='affinity',
            create_using=nx.Graph()
        )
        layer_graphs['L3_hydro'] = G_hydro
        log(f"  ✓ L3_hydro: {G_hydro.number_of_nodes()} nodos, {G_hydro.number_of_edges()} aristas")
    
    # L4: Morfométrica (S, opcional)
    df_morpho = capas_func.get('attr_S_mmm_IntraSubSub')
    if df_morpho is not None and len(df_morpho) > 0:
        G_morpho = nx.from_pandas_edgelist(
            df_morpho,
            source='link_origen',
            target='link_destino',
            edge_attr='affinity',
            create_using=nx.Graph()
        )
        layer_graphs['L4_morpho'] = G_morpho
        log(f"  ✓ L4_morpho: {G_morpho.number_of_nodes()} nodos, {G_morpho.number_of_edges()} aristas")
    
    return layer_graphs


def compute_multilayer_metrics(gdf, G_flow, capas_func):
    """
    FUNCIÓN PRINCIPAL FASE 2
    
    Calcula métricas multi-capa sin estructura multiplex formal:
    - Betweenness centralidad por capa
    - Rankings normalizados [0,1]
    - Centralidad multiplex geométrica
    - Identificación de super-críticos (regla AND)
    - Dominancia Pareto (opcional)
    
    NOTA v3.2.0:
    Las capas funcionales ya vienen filtradas por orden gracias a build_attr_edges
    
    Parámetros:
    -----------
    gdf : GeoDataFrame con atributos de segmentos
    G_flow : Grafo dirigido de flujo (L1)
    capas_func : dict con capas funcionales del M13E
    
    Retorna:
    --------
    DataFrame con columnas:
        - rank_L1_flow, rank_L2_sync, rank_L3_hydro
        - cent_multiplex_geo
        - es_supercritico (bool)
        - es_pareto (bool)
        - score_multilayer_weighted (opcional)
    """
    log("\n" + "="*70)
    log("FASE 2: ANÁLISIS MULTI-CAPA (PSEUDO-MULTIPLEX)", 'START')
    log("="*70)
    
    all_nodes = set(G_flow.nodes())
    log(f"Total de nodos para análisis: {len(all_nodes)}")
    
    # ─────────────────────────────────────────────────────────────────
    # PASO 1: Construir grafos por capa
    # ─────────────────────────────────────────────────────────────────
    layer_graphs = build_layer_graphs_from_capas(capas_func)
    
    # ─────────────────────────────────────────────────────────────────
    # PASO 2: Calcular betweenness por capa
    # ─────────────────────────────────────────────────────────────────
    log("\nCalculando betweenness por capa...")
    
    # L1: Flujo (dirigido, ponderado)
    log("  - L1 (flujo): betweenness centralidad...")
    if len(G_flow) > 5000:
        k_sample = min(2500, len(G_flow) // 2)
        betw_L1 = nx.betweenness_centrality(G_flow, k=k_sample, weight='weight', normalized=True)
        log(f"    (Aproximación con k={k_sample} para grafos grandes)")
    else:
        betw_L1 = nx.betweenness_centrality(G_flow, weight='weight', normalized=True)
    
    # L2: Sincronía temporal (no dirigido, ponderado)
    betw_L2 = {}
    if 'L2_sync' in layer_graphs:
        log("  - L2 (sincronía Tc): betweenness centralidad...")
        G_sync = layer_graphs['L2_sync']
        if len(G_sync) > 5000:
            k_sample = min(2500, len(G_sync) // 2)
            betw_L2 = nx.betweenness_centrality(G_sync, k=k_sample, weight='affinity', normalized=True)
        else:
            betw_L2 = nx.betweenness_centrality(G_sync, weight='affinity', normalized=True)
    else:
        log("  ⚠ L2 (sincronía) no disponible, usando valores 0", 'WARN')
    
    # L3: Afinidad hidráulica (no dirigido, ponderado)
    betw_L3 = {}
    if 'L3_hydro' in layer_graphs:
        log("  - L3 (afinidad Q): betweenness centralidad...")
        G_hydro = layer_graphs['L3_hydro']
        if len(G_hydro) > 5000:
            k_sample = min(2500, len(G_hydro) // 2)
            betw_L3 = nx.betweenness_centrality(G_hydro, k=k_sample, weight='affinity', normalized=True)
        else:
            betw_L3 = nx.betweenness_centrality(G_hydro, weight='affinity', normalized=True)
    else:
        log("  ⚠ L3 (hidráulica) no disponible, usando valores 0", 'WARN')
    
    # ─────────────────────────────────────────────────────────────────
    # PASO 3: Normalizar a ranks (percentiles)
    # ─────────────────────────────────────────────────────────────────
    log("\nNormalizando centralidades a percentiles [0,1]...")
    
    rank_L1 = normalize_to_rank(betw_L1, all_nodes)
    rank_L2 = normalize_to_rank(betw_L2, all_nodes)
    rank_L3 = normalize_to_rank(betw_L3, all_nodes)
    
    log(f"  ✓ Ranks calculados para {len(all_nodes)} nodos")
    
    # ─────────────────────────────────────────────────────────────────
    # PASO 4: Métricas compuestas
    # ─────────────────────────────────────────────────────────────────
    log("\nCalculando métricas compuestas...")
    
    results = {}
    threshold_supercrit = PESOS_MULTILAYER['THRESHOLD_SUPERCRIT']
    w1 = PESOS_MULTILAYER['W_L1_FLOW']
    w2 = PESOS_MULTILAYER['W_L2_SYNC']
    w3 = PESOS_MULTILAYER['W_L3_HYDRO']
    
    for node in all_nodes:
        r1 = rank_L1.get(node, 0.0)
        r2 = rank_L2.get(node, 0.0)
        r3 = rank_L3.get(node, 0.0)
        
        # 1. Media geométrica ponderada
        cent_geo = compute_geometric_mean(r1, r2, r3, w1, w2, w3)
        
        # 2. Super-crítico (regla AND estricta)
        is_supercrit = (r1 >= threshold_supercrit and 
                       r2 >= threshold_supercrit and 
                       r3 >= threshold_supercrit)
        
        # 3. Score ponderado simple (backup/comparación)
        score_weighted = w1*r1 + w2*r2 + w3*r3
        
        results[node] = {
            'rank_L1_flow': r1,
            'rank_L2_sync': r2,
            'rank_L3_hydro': r3,
            'cent_multiplex_geo': cent_geo,
            'score_multilayer_weighted': score_weighted,
            'es_supercritico': is_supercrit
        }
    
    # ─────────────────────────────────────────────────────────────────
    # PASO 5: Dominancia Pareto (opcional)
    # ─────────────────────────────────────────────────────────────────
    log("\nIdentificando frente de Pareto...")
    
    pareto_front = set()
    nodes_list = list(all_nodes)
    
    for i, node_i in enumerate(nodes_list):
        ri1 = results[node_i]['rank_L1_flow']
        ri2 = results[node_i]['rank_L2_sync']
        ri3 = results[node_i]['rank_L3_hydro']
        
        is_dominated = False
        for node_j in nodes_list:
            if node_i == node_j:
                continue
            
            rj1 = results[node_j]['rank_L1_flow']
            rj2 = results[node_j]['rank_L2_sync']
            rj3 = results[node_j]['rank_L3_hydro']
            
            # node_j domina a node_i si es >= en todas las dimensiones y > en al menos una
            if (rj1 >= ri1 and rj2 >= ri2 and rj3 >= ri3 and
                (rj1 > ri1 or rj2 > ri2 or rj3 > ri3)):
                is_dominated = True
                break
        
        if not is_dominated:
            pareto_front.add(node_i)
    
    for node in results:
        results[node]['es_pareto'] = (node in pareto_front)
    
    log(f"  ✓ Frente de Pareto: {len(pareto_front)} nodos no dominados")
    
    # ─────────────────────────────────────────────────────────────────
    # PASO 6: Estadísticas finales
    # ─────────────────────────────────────────────────────────────────
    df_results = pd.DataFrame.from_dict(results, orient='index')
    df_results.index.name = 'link_id'
    
    n_supercrit = df_results['es_supercritico'].sum()
    n_pareto = df_results['es_pareto'].sum()
    
    log("\n" + "="*70)
    log("RESUMEN ANÁLISIS MULTI-CAPA")
    log("="*70)
    log(f"Nodos SUPER-CRÍTICOS (AND en todas las capas): {n_supercrit}")
    log(f"Nodos en frente de PARETO: {n_pareto}")
    log(f"Top 10 por centralidad geométrica:")
    
    top10 = df_results.nlargest(10, 'cent_multiplex_geo')
    for idx, row in top10.iterrows():
        log(f"  {idx}: geo={row['cent_multiplex_geo']:.3f} | "
            f"L1={row['rank_L1_flow']:.2f} L2={row['rank_L2_sync']:.2f} L3={row['rank_L3_hydro']:.2f}")
    
    log("="*70 + "\n")
    
    return df_results


def export_multilayer_results(df_multilayer, gdf, gpkg_path):
    """
    Exporta resultados del análisis multi-capa al GPKG
    
    Agrega columnas de métricas multiplex a la capa de nodos y
    exporta tabla de super-críticos.
    """
    log("Exportando resultados multi-capa al GPKG...", 'START')
    
    # Unir resultados con GeoDataFrame
    gdf_merged = gdf.copy()
    gdf_merged = gdf_merged.set_index(ID_COL)
    
    # Agregar columnas multilayer
    for col in df_multilayer.columns:
        gdf_merged[col] = df_multilayer[col]
    
    gdf_merged = gdf_merged.reset_index()
    
    # Exportar capa de nodos con métricas multiplex
    gdf_points = gpd.GeoDataFrame(
        gdf_merged,
        geometry=[Point(x, y) for x, y in zip(gdf_merged['x'], gdf_merged['y'])],
        crs=CRS
    )
    
    gdf_points.to_file(gpkg_path, layer="M13_Nodos_Multiplex", driver="GPKG")
    log(f"  ✓ M13_Nodos_Multiplex: {len(gdf_points)} nodos con métricas multi-capa")
    
    # Exportar tabla de super-críticos
    df_supercrit = gdf_merged[gdf_merged['es_supercritico'] == True].copy()
    
    if len(df_supercrit) > 0:
        # Seleccionar columnas relevantes
        cols_export = [
            ID_COL, 'CVE_SUBCUE', 'ID_SUBRAMA', 'ID_SUBRAMA_ORD', 'ID_SUBSUBRAMA',  # NUEVO: ID_SUBRAMA_ORD
            'rank_L1_flow', 'rank_L2_sync', 'rank_L3_hydro',
            'cent_multiplex_geo', 'score_multilayer_weighted',
            'es_supercritico', 'es_pareto',
            'FS_1h', 'ratio_Qpico_Qbf_1h', 'Tc_h_accumulated',
            'Q_out_m3s_topo_1h_accumulated', 'A_topo_up_m2'
        ]
        
        cols_available = [c for c in cols_export if c in df_supercrit.columns]
        df_supercrit_export = df_supercrit[cols_available]
        
        # Ordenar por centralidad geométrica
        df_supercrit_export = df_supercrit_export.sort_values(
            'cent_multiplex_geo', ascending=False
        )
        
        # Guardar como CSV
        csv_path = Path(gpkg_path).parent / 'tablas' / 'M13_SUPERCRITICOS_MultiCapa.csv'
        df_supercrit_export.to_csv(csv_path, index=False)
        log(f"  ✓ M13_SUPERCRITICOS_MultiCapa.csv: {len(df_supercrit)} nodos")
    else:
        log("  ⚠ No se encontraron nodos super-críticos", 'WARN')
    
    # Exportar tabla de Pareto
    df_pareto = gdf_merged[gdf_merged['es_pareto'] == True].copy()
    
    if len(df_pareto) > 0:
        cols_available = [c for c in cols_export if c in df_pareto.columns]
        df_pareto_export = df_pareto[cols_available]
        df_pareto_export = df_pareto_export.sort_values(
            'cent_multiplex_geo', ascending=False
        )
        
        csv_path = Path(gpkg_path).parent / 'tablas' / 'M13_PARETO_MultiCapa.csv'
        df_pareto_export.to_csv(csv_path, index=False)
        log(f"  ✓ M13_PARETO_MultiCapa.csv: {len(df_pareto)} nodos")


def visualizar_multilayer_analysis(df_multilayer, carpetas):
    """
    Genera visualizaciones del análisis multi-capa
    """
    log("Generando visualizaciones multi-capa...", 'START')
    
    # ─────────────────────────────────────────────────────────────────
    # GRÁFICA 1: Distribución de centralidades por capa
    # ─────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('Análisis Multi-Capa: Distribución de Centralidades', 
                 fontsize=16, fontweight='bold')
    
    # L1
    axes[0,0].hist(df_multilayer['rank_L1_flow'], bins=50, 
                   color='steelblue', alpha=0.7, edgecolor='black')
    axes[0,0].axvline(0.8, color='red', linestyle='--', 
                     label='Umbral super-crítico (0.8)')
    axes[0,0].set_xlabel('Rank L1 (Flujo)')
    axes[0,0].set_ylabel('Frecuencia')
    axes[0,0].set_title('Capa L1: Estructura de Flujo')
    axes[0,0].legend()
    axes[0,0].grid(alpha=0.3)
    
    # L2
    axes[0,1].hist(df_multilayer['rank_L2_sync'], bins=50, 
                   color='orange', alpha=0.7, edgecolor='black')
    axes[0,1].axvline(0.8, color='red', linestyle='--', 
                     label='Umbral super-crítico (0.8)')
    axes[0,1].set_xlabel('Rank L2 (Sincronía Tc)')
    axes[0,1].set_ylabel('Frecuencia')
    axes[0,1].set_title('Capa L2: Sincronía Temporal')
    axes[0,1].legend()
    axes[0,1].grid(alpha=0.3)
    
    # L3
    axes[1,0].hist(df_multilayer['rank_L3_hydro'], bins=50, 
                   color='green', alpha=0.7, edgecolor='black')
    axes[1,0].axvline(0.8, color='red', linestyle='--', 
                     label='Umbral super-crítico (0.8)')
    axes[1,0].set_xlabel('Rank L3 (Afinidad Q)')
    axes[1,0].set_ylabel('Frecuencia')
    axes[1,0].set_title('Capa L3: Afinidad Hidráulica')
    axes[1,0].legend()
    axes[1,0].grid(alpha=0.3)
    
    # Centralidad geométrica
    axes[1,1].hist(df_multilayer['cent_multiplex_geo'], bins=50, 
                   color='purple', alpha=0.7, edgecolor='black')
    axes[1,1].set_xlabel('Centralidad Multiplex (Geométrica)')
    axes[1,1].set_ylabel('Frecuencia')
    axes[1,1].set_title('Centralidad Compuesta (Media Geométrica)')
    axes[1,1].grid(alpha=0.3)
    
    plt.tight_layout()
    out_path = carpetas['graficas'] / 'M13_MultiLayer_Distribuciones.png'
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close()
    log(f"  ✓ {out_path.name}")
    
    # ─────────────────────────────────────────────────────────────────
    # GRÁFICA 2: Scatter L1 vs L2 vs L3
    # ─────────────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(15, 5))
    
    # L1 vs L2
    ax1 = fig.add_subplot(131)
    sc1 = ax1.scatter(df_multilayer['rank_L1_flow'], 
                     df_multilayer['rank_L2_sync'],
                     c=df_multilayer['cent_multiplex_geo'],
                     cmap='YlOrRd', alpha=0.6, s=20)
    ax1.axhline(0.8, color='red', linestyle='--', alpha=0.5)
    ax1.axvline(0.8, color='red', linestyle='--', alpha=0.5)
    ax1.set_xlabel('Rank L1 (Flujo)')
    ax1.set_ylabel('Rank L2 (Sincronía)')
    ax1.set_title('L1 vs L2')
    ax1.grid(alpha=0.3)
    plt.colorbar(sc1, ax=ax1, label='Cent. Multiplex')
    
    # L1 vs L3
    ax2 = fig.add_subplot(132)
    sc2 = ax2.scatter(df_multilayer['rank_L1_flow'], 
                     df_multilayer['rank_L3_hydro'],
                     c=df_multilayer['cent_multiplex_geo'],
                     cmap='YlOrRd', alpha=0.6, s=20)
    ax2.axhline(0.8, color='red', linestyle='--', alpha=0.5)
    ax2.axvline(0.8, color='red', linestyle='--', alpha=0.5)
    ax2.set_xlabel('Rank L1 (Flujo)')
    ax2.set_ylabel('Rank L3 (Hidráulica)')
    ax2.set_title('L1 vs L3')
    ax2.grid(alpha=0.3)
    plt.colorbar(sc2, ax=ax2, label='Cent. Multiplex')
    
    # L2 vs L3
    ax3 = fig.add_subplot(133)
    sc3 = ax3.scatter(df_multilayer['rank_L2_sync'], 
                     df_multilayer['rank_L3_hydro'],
                     c=df_multilayer['cent_multiplex_geo'],
                     cmap='YlOrRd', alpha=0.6, s=20)
    ax3.axhline(0.8, color='red', linestyle='--', alpha=0.5)
    ax3.axvline(0.8, color='red', linestyle='--', alpha=0.5)
    ax3.set_xlabel('Rank L2 (Sincronía)')
    ax3.set_ylabel('Rank L3 (Hidráulica)')
    ax3.set_title('L2 vs L3')
    ax3.grid(alpha=0.3)
    plt.colorbar(sc3, ax=ax3, label='Cent. Multiplex')
    
    plt.suptitle('Relaciones Entre Capas - Zona Roja = Super-Críticos Potenciales', 
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    out_path = carpetas['graficas'] / 'M13_MultiLayer_Scatter.png'
    plt.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close()
    log(f"  ✓ {out_path.name}")
    
    # ─────────────────────────────────────────────────────────────────
    # GRÁFICA 3: TOP 20 super-críticos
    # ─────────────────────────────────────────────────────────────────
    df_supercrit = df_multilayer[df_multilayer['es_supercritico'] == True]
    
    if len(df_supercrit) > 0:
        top20 = df_supercrit.nlargest(20, 'cent_multiplex_geo')
        
        fig, ax = plt.subplots(figsize=(12, 8))
        
        x = np.arange(len(top20))
        width = 0.25
        
        ax.bar(x - width, top20['rank_L1_flow'], width, 
               label='L1 (Flujo)', color='steelblue', alpha=0.8)
        ax.bar(x, top20['rank_L2_sync'], width, 
               label='L2 (Sincronía)', color='orange', alpha=0.8)
        ax.bar(x + width, top20['rank_L3_hydro'], width, 
               label='L3 (Hidráulica)', color='green', alpha=0.8)
        
        ax.axhline(0.8, color='red', linestyle='--', 
                  label='Umbral super-crítico', linewidth=2)
        
        ax.set_xlabel('Nodos Super-Críticos (TOP 20)', fontsize=12)
        ax.set_ylabel('Rank Normalizado [0,1]', fontsize=12)
        ax.set_title('TOP 20 Nodos Super-Críticos - Rankings por Capa', 
                    fontsize=14, fontweight='bold')
        ax.set_xticks(x)
        ax.set_xticklabels([str(idx) for idx in top20.index], rotation=45, ha='right')
        ax.legend()
        ax.grid(axis='y', alpha=0.3)
        
        plt.tight_layout()
        out_path = carpetas['graficas'] / 'M13_MultiLayer_TOP20_Supercriticos.png'
        plt.savefig(out_path, dpi=300, bbox_inches='tight')
        plt.close()
        log(f"  ✓ {out_path.name}")

# ═══════════════════════════════════════════════════════════════════
# FUNCIONES DEL M13 v3.1 ORIGINAL (ANÁLISIS DE RIESGO)
# Bloque conservado desde v3.1.5 con ajustes menores
# ═══════════════════════════════════════════════════════════════════

def _safe_div(a, b, default=np.nan):
    """División segura con manejo de NaN/Inf"""
    try:
        b = float(b)
        if b == 0.0 or np.isnan(b) or np.isinf(b):
            return default
        a = float(a)
        if np.isnan(a) or np.isinf(a):
            return default
        return a / b
    except Exception:
        return default


def _coalesce(*vals):
    """Retorna el primer valor no-nulo de la lista"""
    for v in vals:
        try:
            if v is None:
                continue
            if isinstance(v, (int, float)):
                if np.isnan(v) or np.isinf(v):
                    continue
            return v
        except Exception:
            continue
    return None


def _ensure_columns(gdf: gpd.GeoDataFrame, defaults: dict) -> gpd.GeoDataFrame:
    """Asegura que existan columnas con valores por defecto"""
    gdf = gdf.copy()
    for col, val in defaults.items():
        if col not in gdf.columns:
            gdf[col] = val
    return gdf


def _clasificar_nivel_criticidad(fs_val, ratio_val, overtop_flag) -> int:
    """
    Clasifica nivel de criticidad en escala 1-5
    
    Parámetros:
    -----------
    fs_val : Factor de seguridad (Qbf / Q_pico)
    ratio_val : Ratio Q_pico / Qbf
    overtop_flag : Bandera de desbordamiento
    
    Retorna:
    --------
    int : Nivel de criticidad (1=bajo, 5=crítico)
    """
    try:
        fs = float(fs_val) if fs_val is not None else np.inf
    except Exception:
        fs = np.inf
    try:
        ratio = float(ratio_val) if ratio_val is not None else 0.0
    except Exception:
        ratio = 0.0
    ov = 1 if str(overtop_flag) in ("1", "True", "true") else 0

    fs_crit = UMBRALES.get('FS_CRITICO', 1.0)
    fs_alto = UMBRALES.get('FS_ALTO', 1.2)
    ratio_crit = UMBRALES.get('RATIO_CRITICO', 1.5)

    if ov and (fs <= fs_crit or ratio >= ratio_crit):
        return 5
    if ov or fs <= fs_crit or ratio >= ratio_crit:
        return 4
    if fs <= fs_alto or ratio >= 1.2:
        return 3
    if fs <= 1.5 or ratio >= 1.05:
        return 2
    return 1


def preparar_campos_riesgo(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Prepara y calcula campos de riesgo hidrológico
    
    Calcula:
    - ratio_Qpico_Qbf_1h (si falta)
    - FS_1h (si falta)
    - flag_exceed_Qbf_1h
    - flag_overtop_1h
    - Nivel_Criticidad
    - categoria_sincronia
    """
    gdf = gdf.copy()
    gdf = _ensure_columns(gdf, {
        'Qbf_m3s': np.nan,
        'Q_out_m3s_topo_1h_accumulated': np.nan,
        'FS_1h': np.nan,
        'ratio_Qpico_Qbf_1h': np.nan,
        'flag_exceed_Qbf_1h': np.nan,
        'flag_overtop_1h': np.nan,
        'Nivel_Criticidad': np.nan
    })

    Q_out_1h = gdf['Q_out_m3s_topo_1h_accumulated'].astype(float).replace([np.inf, -np.inf], np.nan)
    Qbf = gdf['Qbf_m3s'].astype(float).replace([np.inf, -np.inf], np.nan)

    ratio_calc = Q_out_1h.combine(Qbf, lambda q, qb: _safe_div(q, qb, default=np.nan))
    na_ratio = gdf['ratio_Qpico_Qbf_1h'].isna()
    gdf.loc[na_ratio, 'ratio_Qpico_Qbf_1h'] = ratio_calc[na_ratio]

    fs_calc = Qbf.combine(Q_out_1h, lambda qb, q: _safe_div(qb, q, default=np.nan))
    na_fs = gdf['FS_1h'].isna()
    gdf.loc[na_fs, 'FS_1h'] = fs_calc[na_fs]

    exceed_calc = (Q_out_1h > (Qbf * 1.0)).astype(int)
    overtop_calc = (Q_out_1h > (Qbf * 1.05)).astype(int)

    na_exc = gdf['flag_exceed_Qbf_1h'].isna()
    gdf.loc[na_exc, 'flag_exceed_Qbf_1h'] = exceed_calc[na_exc]
    na_ov = gdf['flag_overtop_1h'].isna()
    gdf.loc[na_ov, 'flag_overtop_1h'] = overtop_calc[na_ov]

    falt_mask = gdf['Nivel_Criticidad'].isna()
    if falt_mask.any():
        gdf.loc[falt_mask, 'Nivel_Criticidad'] = [
            _clasificar_nivel_criticidad(fs, rt, ov)
            for fs, rt, ov in zip(
                gdf.loc[falt_mask, 'FS_1h'],
                gdf.loc[falt_mask, 'ratio_Qpico_Qbf_1h'],
                gdf.loc[falt_mask, 'flag_overtop_1h']
            )
        ]

    if 'categoria_sincronia' not in gdf.columns:
        try:
            p70 = np.nanpercentile(Q_out_1h.values, 70)
        except Exception:
            p70 = np.nan

        def _cat_sync(row):
            if int(_coalesce(row.get('flag_exceed_Qbf_1h'), 0)) == 1:
                q = row.get('Q_out_m3s_topo_1h_accumulated', np.nan)
                try:
                    if np.isfinite(p70) and float(q) >= p70:
                        return 'ALTA'
                    return 'MEDIA'
                except Exception:
                    return 'MEDIA'
            return 'BAJA'

        gdf['categoria_sincronia'] = gdf.apply(_cat_sync, axis=1)

    return gdf


def agregar_n_emisores(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Calcula número de emisores (predecesores) para cada nodo
    """
    gdf = gdf.copy()
    if 'n_emisores' not in gdf.columns:
        gdf['n_emisores'] = np.nan
    try:
        Gtmp = build_flow_graph(gdf)
        indeg = {n: len(list(Gtmp.predecessors(n))) for n in Gtmp.nodes()}
        missing = gdf['n_emisores'].isna()
        gdf.loc[missing, 'n_emisores'] = gdf.loc[missing, ID_COL].astype(int).map(indeg).fillna(0).astype(int)
    except Exception:
        indeg_df = (
            gdf[[ID_COL, DOWN_COL]]
            .dropna(subset=[DOWN_COL])
            .groupby(DOWN_COL, dropna=True)
            .size()
            .reset_index(name='cnt')
        )
        indeg_df[DOWN_COL] = indeg_df[DOWN_COL].astype(int)
        gdf = gdf.merge(indeg_df, how='left', left_on=ID_COL, right_on=DOWN_COL)
        gdf['n_emisores'] = np.where(gdf['n_emisores'].isna(), gdf['cnt'], gdf['n_emisores'])
        gdf.drop(columns=[c for c in ['cnt', DOWN_COL+'_y'] if c in gdf.columns], errors='ignore', inplace=True)
        if ID_COL+'_x' in gdf.columns:
            gdf.rename(columns={ID_COL+'_x': ID_COL}, inplace=True)
        if DOWN_COL+'_x' in gdf.columns:
            gdf.rename(columns={DOWN_COL+'_x': DOWN_COL}, inplace=True)
    gdf['n_emisores'] = gdf['n_emisores'].fillna(0).astype(int)
    return gdf


def enriquecer_insumo_m13(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Enriquece el insumo con campos calculados necesarios para M13
    """
    gdf = preparar_campos_riesgo(gdf)
    gdf = agregar_n_emisores(gdf)

    # Nota v3.2.0: ID_SUBRAMA_ORD ya se genera en label_subbranches
    # Solo verificamos que exista
    if 'ID_SUBRAMA' not in gdf.columns or 'ID_SUBSUBRAMA' not in gdf.columns:
        try:
            gdf = label_subbranches(gdf)
        except Exception:
            gdf = _ensure_columns(gdf, {
                'ID_SUBRAMA': None, 
                'ID_SUBSUBRAMA': None,
                'ID_SUBRAMA_ORD': None
            })

    if 'x' not in gdf.columns or 'y' not in gdf.columns:
        try:
            gdf = add_midpoints(gdf)
        except Exception:
            gdf = _ensure_columns(gdf, {'x': np.nan, 'y': np.nan})

    return gdf


def validar_insumo_minimo_m13(gdf: gpd.GeoDataFrame) -> None:
    """
    Valida que el insumo contenga columnas mínimas requeridas
    """
    req = [
        ID_COL, DOWN_COL, 'geometry', 'CVE_SUBCUE',
        'Qbf_m3s', 'A_topo_up_m2',
        'Q_out_m3s_topo_1h_accumulated', 'FS_1h',
        'ratio_Qpico_Qbf_1h', 'Nivel_Criticidad'
    ]
    falt = [c for c in req if c not in gdf.columns]
    if falt:
        log(f"⚠ Insumo M13 incompleto. Faltan columnas: {falt}", 'WARN')
    else:
        log("✓ Insumo M13 validado.", 'INFO')


def resumen_riesgo_por_subcuenca(gdf: gpd.GeoDataFrame) -> pd.DataFrame:
    """
    Genera resumen de riesgo agregado por subcuenca
    """
    if 'CVE_SUBCUE' not in gdf.columns:
        return pd.DataFrame()

    df = gdf.copy()
    df['Nivel_Criticidad'] = df['Nivel_Criticidad'].fillna(1).astype(int)
    df['flag_overtop_1h'] = df['flag_overtop_1h'].fillna(0).astype(int)
    df['flag_exceed_Qbf_1h'] = df['flag_exceed_Qbf_1h'].fillna(0).astype(int)

    agg = df.groupby('CVE_SUBCUE', dropna=False).agg(
        n_segmentos=('link_id', 'count'),
        n_criticos=('Nivel_Criticidad', lambda s: int((s >= 3).sum())),
        n_muy_altos=('Nivel_Criticidad', lambda s: int((s >= 4).sum())),
        n_overtop=('flag_overtop_1h', 'sum'),
        area_total_km2=('A_topo_up_m2', lambda s: float(np.nansum(s)) / 1e6),
        qbf_med_m3s=('Qbf_m3s', 'median'),
        fs_p25=('FS_1h', lambda s: float(np.nanpercentile(s, 25)) if s.notna().any() else np.nan)
    ).reset_index()

    agg['dens_criticos_pct'] = (agg['n_criticos'] / agg['n_segmentos'].replace(0, np.nan)) * 100.0
    agg['dens_overtop_pct'] = (agg['n_overtop'] / agg['n_segmentos'].replace(0, np.nan)) * 100.0

    dens_thr = UMBRALES.get('HOTSPOT_DENSITY', 30.0)
    agg['es_hotspot'] = (agg['dens_criticos_pct'] > dens_thr).astype(bool)

    return agg


def construir_grafo_hidrologico(gdf: gpd.GeoDataFrame, tipo_peso: str = 'riesgo') -> nx.DiGraph:
    """
    Construye un grafo dirigido u->v a partir de (link_id -> downstream).
    
    Parámetros:
    -----------
    gdf : GeoDataFrame con campos hidrológicos
    tipo_peso : 'riesgo' o 'temporal'
        - 'riesgo': weight = 1 / max(EPS, score_riesgo(v))
        - 'temporal': weight = max(EPS, |Tc_u - Tc_v|)
    
    Retorna:
    --------
    nx.DiGraph con nodos y aristas ponderadas
    
    Notas:
    ------
    - Ignora downstream inválidos (-1, 0, None, NaN)
    - score_riesgo(v) combina FS_1h, ratio_Qpico_Qbf_1h y Q_out_1h (acotado)
    """
    G = nx.DiGraph()

    # Añadir nodos con atributos clave
    keep = [ID_COL, DOWN_COL, 'FS_1h', 'ratio_Qpico_Qbf_1h',
            'Q_out_m3s_topo_1h_accumulated', 'Tc_h_accumulated',
            'CVE_SUBCUE', 'ID_SUBRAMA', 'ID_SUBSUBRAMA', 'ID_SUBRAMA_ORD']  # NUEVO: ID_SUBRAMA_ORD
    cols = [c for c in keep if c in gdf.columns]
    
    for _, r in gdf[cols].iterrows():
        try:
            u = int(r[ID_COL])
        except Exception:
            continue
        # Copia de atributos salvo downstream
        attrs = {k: r.get(k) for k in r.index if k != DOWN_COL}
        G.add_node(u, **attrs)

    # Helper numérico
    def _f(x):
        try:
            x = float(x)
            return np.nan if not np.isfinite(x) else x
        except Exception:
            return np.nan

    # Función de score de riesgo evaluada en el receptor (v)
    def _risk_score(v):
        fs  = _f(G.nodes[v].get('FS_1h', np.nan))
        rat = _f(G.nodes[v].get('ratio_Qpico_Qbf_1h', np.nan))
        q1h = _f(G.nodes[v].get('Q_out_m3s_topo_1h_accumulated', np.nan))
        # Componentes acotadas y sin explotar:
        c_fs  = (1.0 / max(EPS, fs)) if np.isfinite(fs) else 0.0
        c_rat = rat if np.isfinite(rat) else 0.0
        c_q   = (q1h / (1.0 + max(0.0, q1h))) if np.isfinite(q1h) else 0.0
        return max(0.0, c_fs + c_rat + c_q)

    # Añadir aristas válidas y asignar pesos
    for _, r in gdf[[ID_COL, DOWN_COL]].dropna(subset=[ID_COL]).iterrows():
        try:
            u = int(r[ID_COL])
            v = r.get(DOWN_COL, None)
            if pd.isna(v):
                continue
            v = int(v)
            # Filtro de downstream inválido o inexistente
            if v <= 0 or v == -1 or v not in G.nodes or u not in G.nodes:
                continue
        except Exception:
            continue

        # Peso según modo
        if tipo_peso == 'temporal':
            tc_u = _f(G.nodes[u].get('Tc_h_accumulated', np.nan))
            tc_v = _f(G.nodes[v].get('Tc_h_accumulated', np.nan))
            w = max(EPS, abs((tc_v if np.isfinite(tc_v) else 0.0) -
                             (tc_u if np.isfinite(tc_u) else 0.0)))
        else:  # 'riesgo' por defecto
            score = _risk_score(v)  # riesgo del receptor
            w = 1.0 / max(EPS, score)

        G.add_edge(u, v, weight=w)

    return G


def calcular_metricas_topologicas_base(G: nx.DiGraph) -> dict:
    """
    Métricas base topológicas (no específicas de riesgo):
    - betweenness_topo (sin peso)
    - pagerank_topo (sin peso)
    """
    bet = nx.betweenness_centrality(G, normalized=True)
    pr  = nx.pagerank(G, alpha=0.85)
    return {
        'betweenness_topo': bet,
        'pagerank_topo': pr
    }


def calcular_betweenness_de_riesgo(G: nx.DiGraph) -> dict:
    """
    Betweenness ponderado por 'weight' si existe; de lo contrario, sin peso.
    """
    use_weight = 'weight' if len(G.edges()) > 0 and 'weight' in next(iter(G.edges(data=True)))[2] else None
    return nx.betweenness_centrality(G, weight=use_weight, normalized=True)


def calcular_pagerank_de_propagacion(G: nx.DiGraph) -> dict:
    """
    PageRank ponderado por 'weight' si existe; de lo contrario, sin peso.
    """
    use_weight = 'weight' if len(G.edges()) > 0 and 'weight' in next(iter(G.edges(data=True)))[2] else None
    return nx.pagerank(G, alpha=0.85, weight=use_weight)


def identificar_cuellos_hidraulicos(G: nx.DiGraph, metricas: dict, top_k: int = 50) -> pd.DataFrame:
    """
    Cuellos = nodos con mayor betweenness de riesgo.
    Devuelve DataFrame con link_id y betweenness_riesgo.
    """
    bet = metricas.get('calculated_betweenness_riesgo') or metricas.get('betweenness_riesgo', {})
    if not bet:
        bet = calcular_betweenness_de_riesgo(G)
        metricas['betweenness_riesgo'] = bet
    df = pd.DataFrame([
        {'link_id': int(n), 'betweenness_riesgo': float(v)}
        for n, v in bet.items()
    ]).sort_values('betweenness_riesgo', ascending=False)
    return df.head(top_k)


def identificar_grupos_sincronicos(G: nx.DiGraph, ventana_tc: float = 0.5):
    """
    Agrupa nodos por proximidad de Tc_h_accumulated (± ventana)
    y devuelve lista de grupos (cada grupo = set de nodos).
    Solo se reportan grupos con tamaño >= 3.
    """
    # Extrae Tc
    tc = {n: G.nodes[n].get('Tc_h_accumulated') for n in G.nodes()}
    # Filtra válidos
    valid = {n: float(v) for n, v in tc.items() if v is not None and np.isfinite(v)}
    if not valid:
        return []
    # Ordena por Tc y agrupa en ventanas deslizantes
    arr = sorted(valid.items(), key=lambda x: x[1])
    grupos = []
    i = 0
    n = len(arr)
    while i < n:
        j = i + 1
        base = arr[i][1]
        grupo = [arr[i][0]]
        while j < n and (arr[j][1] - base) <= ventana_tc:
            grupo.append(arr[j][0])
            j += 1
        if len(grupo) >= 3:
            grupos.append(set(grupo))
        i = j
    return grupos


def analizar_propagacion_temporal(G: nx.DiGraph, nodo_inicio: int, profundidad_max: int = 5) -> pd.DataFrame:
    """
    BFS simple sobre G para estimar propagación (en pasos) desde nodo_inicio.
    """
    if nodo_inicio not in G:
        return pd.DataFrame(columns=['origin','node','step'])
    visit = {nodo_inicio: 0}
    q = deque([nodo_inicio])
    while q:
        u = q.popleft()
        d = visit[u]
        if d >= profundidad_max:
            continue
        for v in G.successors(u):
            if v not in visit:
                visit[v] = d + 1
                q.append(v)
    df = pd.DataFrame([{'origin': nodo_inicio, 'node': k, 'step': v} for k, v in visit.items() if k != nodo_inicio])
    return df.sort_values('step')


def calcular_score_priorizacion(G: nx.DiGraph, metricas: dict) -> pd.DataFrame:
    """
    Score compuesto a partir de:
      - betweenness_riesgo
      - pagerank_propagacion
      - betweenness_topo (backup)
    Normaliza a [0,1] por percentil y calcula prioridad por cuartiles.
    """
    # Mapas
    b_r = metricas.get('betweenness_riesgo', {})
    prp = metricas.get('pagerank_propagacion', {})
    b_t = metricas.get('betweenness_topo', {})

    nodes = set(G.nodes())
    def _norm_map(m):
        if not m:
            return {n: 0.0 for n in nodes}
        s = pd.Series({n: float(m.get(n, 0.0)) for n in nodes})
        if s.max() == s.min():
            return {int(k): 0.0 for k in s.index}
        r = s.rank(pct=True)
        return {int(k): float(r.loc[k]) for k in s.index}

    nr = _norm_map(b_r)
    npg = _norm_map(prp)
    nt = _norm_map(b_t)

    # pesos sencillos
    w_r, w_pg, w_t = 0.5, 0.35, 0.15
    rows = []
    for n in nodes:
        score = w_r*nr.get(n,0.0) + w_pg*npg.get(n,0.0) + w_t*nt.get(n,0.0)
        rows.append({'link_id': int(n), 'score_priorizacion': float(score)})

    df = pd.DataFrame(rows).sort_values('score_priorizacion', ascending=False)
    # prioridad por cuartiles
    if not df.empty:
        q = df['score_priorizacion'].quantile([0.2,0.4,0.6,0.8]).to_list()
        def _prio(v):
            if v >= q[3]: return 'CRÍTICA'
            if v >= q[2]: return 'MUY ALTA'
            if v >= q[1]: return 'ALTA'
            if v >= q[0]: return 'MEDIA'
            return 'BAJA'
        df['prioridad'] = df['score_priorizacion'].apply(_prio)
        # sugerencia de intervención placeholder
        df['intervencion_sugerida'] = np.where(df['prioridad'].isin(['CRÍTICA','MUY ALTA']), 'NIDS/Control de pico', 'Monitoreo')
    return df


def analizar_hotspots_espaciales(G: nx.DiGraph, gdf: gpd.GeoDataFrame) -> pd.DataFrame:
    """
    Hotspots por subcuenca: densidad de elementos con prioridad alta (>= ALTA).
    Requiere que luego se fusione con df_priorizacion si se desea mayor detalle.
    """
    # Si ya tienes df_priorizacion fuera, este helper es genérico
    if 'CVE_SUBCUE' not in gdf.columns:
        return pd.DataFrame()
    df = gdf.copy()
    df['Nivel_Criticidad'] = df['Nivel_Criticidad'].fillna(1).astype(int)
    agg = df.groupby('CVE_SUBCUE', dropna=False).agg(
        n_segmentos=('link_id','count'),
        n_criticos=('Nivel_Criticidad', lambda s: int((s >= 3).sum()))
    ).reset_index()
    agg['dens_criticos_pct'] = (agg['n_criticos'] / agg['n_segmentos'].replace(0, np.nan)) * 100.0
    dens_thr = UMBRALES.get('HOTSPOT_DENSITY', 30.0)
    agg['es_hotspot'] = (agg['dens_criticos_pct'] > dens_thr).astype(bool)
    return agg

# ═══════════════════════════════════════════════════════════════════
# VISUALIZACIONES Y EXPORTACIÓN – BLOQUE M13 ORIGINAL
# Conservado desde v3.1.5 con ajustes menores
# ═══════════════════════════════════════════════════════════════════

def preparar_insumo_y_grafos_para_riesgo(gdf: gpd.GeoDataFrame):
    """Prepara insumo y construye grafos para análisis de riesgo"""
    log("Preparando insumo y grafos para análisis de riesgo...", 'START')
    gdf = enriquecer_insumo_m13(gdf)
    validar_insumo_minimo_m13(gdf)
    G_riesgo = construir_grafo_hidrologico(gdf, tipo_peso='riesgo')
    G_temporal = construir_grafo_hidrologico(gdf, tipo_peso='temporal')
    return gdf, G_riesgo, G_temporal


def calcular_metricas_riesgo_original(G_riesgo: nx.DiGraph, gdf: gpd.GeoDataFrame) -> dict:
    """Calcula todas las métricas de riesgo del M13 original"""
    metricas = calcular_metricas_topologicas_base(G_riesgo)
    metricas['betweenness_riesgo'] = calcular_betweenness_de_riesgo(G_riesgo)
    metricas['pagerank_propagacion'] = calcular_pagerank_de_propagacion(G_riesgo)
    metricas['df_cuellos'] = identificar_cuellos_hidraulicos(G_riesgo, metricas)
    metricas['df_hotspots'] = analizar_hotspots_espaciales(G_riesgo, gdf)
    return metricas


def calcular_priorizacion_original(G_riesgo: nx.DiGraph, metricas: dict) -> pd.DataFrame:
    """Calcula score de priorización"""
    return calcular_score_priorizacion(G_riesgo, metricas)


def _map_from_dict(d: dict, key, default=np.nan):
    """Helper para mapear valores desde diccionario"""
    try:
        return d.get(key, default)
    except Exception:
        return default


def fusionar_metricas_en_gdf(gdf: gpd.GeoDataFrame, metricas: dict) -> gpd.GeoDataFrame:
    """
    Fusiona métricas calculadas en el GeoDataFrame original
    
    Añade columnas:
    - M13_betweenness_topo
    - M13_betweenness_riesgo
    - M13_pagerank_topo
    - M13_pagerank_prop
    - M13_score
    - M13_prioridad
    - M13_intervencion
    """
    gdf = gdf.copy()

    betw_topo = metricas.get('betweenness_topo', {})
    betw_risk = metricas.get('betweenness_riesgo', {})
    pr_topo = metricas.get('pagerank_topo', {})
    pr_prop = metricas.get('pagerank_propagacion', {})
    df_prior = metricas.get('df_priorizacion', pd.DataFrame())

    gdf['M13_betweenness_topo'] = gdf[ID_COL].apply(lambda k: _map_from_dict(betw_topo, int(k), default=np.nan))
    gdf['M13_betweenness_riesgo'] = gdf[ID_COL].apply(lambda k: _map_from_dict(betw_risk, int(k), default=np.nan))
    gdf['M13_pagerank_topo'] = gdf[ID_COL].apply(lambda k: _map_from_dict(pr_topo, int(k), default=np.nan))
    gdf['M13_pagerank_prop'] = gdf[ID_COL].apply(lambda k: _map_from_dict(pr_prop, int(k), default=np.nan))

    if not df_prior.empty:
        dfp = df_prior[['link_id', 'score_priorizacion', 'prioridad', 'intervencion_sugerida']].copy()
        dfp.rename(columns={
            'score_priorizacion': 'M13_score',
            'prioridad': 'M13_prioridad',
            'intervencion_sugerida': 'M13_intervencion'
        }, inplace=True)
        gdf = gdf.merge(dfp, how='left', left_on=ID_COL, right_on='link_id')
        if 'link_id_y' in gdf.columns:
            gdf.drop(columns=['link_id_y'], inplace=True)
        if 'link_id_x' in gdf.columns:
            gdf.rename(columns={'link_id_x': 'link_id'}, inplace=True)
    else:
        gdf = _ensure_columns(gdf, {'M13_score': np.nan, 'M13_prioridad': None, 'M13_intervencion': None})

    return gdf


def exportar_geopackage_m13_core(gdf_anot: gpd.GeoDataFrame, metricas: dict, gpkg_salida: Path) -> None:
    """
    Exporta resultados core del M13 a GPKG
    
    Capas:
    - M13_Nodos_Anotados
    - M13_Cuellos_Hidraulicos
    - M13_Hotspots_Subcuencas
    """
    gpkg_salida.parent.mkdir(parents=True, exist_ok=True)

    try:
        gdf_out = gdf_anot.copy()
        gdf_out.to_file(str(gpkg_salida), layer="M13_Nodos_Anotados", driver="GPKG")
        log(f"  ✓ M13_Nodos_Anotados → {gpkg_salida}")
    except Exception as e:
        log(f"  ⚠ No se escribió 'M13_Nodos_Anotados': {e}", 'WARN')

    try:
        df_cuellos = metricas.get('df_cuellos', pd.DataFrame())
        if not df_cuellos.empty:
            gdf_cuellos = gpd.GeoDataFrame(
                df_cuellos.merge(
                    gdf_anot[[ID_COL, 'geometry']],
                    how='left', left_on='link_id', right_on=ID_COL
                ),
                crs=gdf_anot.crs
            )
            gdf_cuellos.drop(columns=[ID_COL], inplace=True, errors='ignore')
            gdf_cuellos.to_file(str(gpkg_salida), layer="M13_Cuellos_Hidraulicos", driver="GPKG")
            log(f"  ✓ M13_Cuellos_Hidraulicos → {gpkg_salida}")
    except Exception as e:
        log(f"  ⚠ No se escribió 'M13_Cuellos_Hidraulicos': {e}", 'WARN')

    try:
        df_hot = metricas.get('df_hotspots', pd.DataFrame())
        if not df_hot.empty:
            gdf_hot = gpd.GeoDataFrame(df_hot, geometry=None)
            gdf_hot.to_file(str(gpkg_salida), layer="M13_Hotspots_Subcuencas", driver="GPKG")
            log(f"  ✓ M13_Hotspots_Subcuencas → {gpkg_salida}")
    except Exception as e:
        log(f"  ⚠ No se escribió 'M13_Hotspots_Subcuencas': {e}", 'WARN')


def analisis_riesgo_original(gdf: gpd.GeoDataFrame):
    """
    Ejecuta análisis de riesgo completo (M13 original)
    
    Retorna:
    --------
    gdf_anot : GeoDataFrame con métricas fusionadas
    metricas : dict con todas las métricas calculadas
    """
    gdf_prep, G_riesgo, G_temporal = preparar_insumo_y_grafos_para_riesgo(gdf)
    metricas = calcular_metricas_riesgo_original(G_riesgo, gdf_prep)
    metricas['df_priorizacion'] = calcular_priorizacion_original(G_riesgo, metricas)

    try:
        top_criticos = metricas['df_cuellos'].head(3)['link_id'].tolist() if len(metricas['df_cuellos']) else []
        propagaciones = {}
        for nodo in top_criticos:
            df_prop = analizar_propagacion_temporal(G_temporal, int(nodo))
            if len(df_prop) > 0:
                propagaciones[int(nodo)] = df_prop
        metricas['propagaciones'] = propagaciones
    except Exception:
        metricas['propagaciones'] = {}

    gdf_anot = fusionar_metricas_en_gdf(gdf_prep, metricas)
    return gdf_anot, metricas


def ejecutar_bloque_m13_v31_original(
    gdf_in: Optional[gpd.GeoDataFrame] = None,
    path_in: Optional[str] = None,
    layer_in: Optional[str] = None,
    gpkg_salida: Optional[Path] = None
):
    """
    Ejecuta bloque completo M13 v3.1 original (análisis de riesgo)
    
    Wrapper de alto nivel para compatibilidad con versiones anteriores
    """
    if gdf_in is None:
        if not path_in or not layer_in:
            raise ValueError("Proporcione gdf_in o bien path_in y layer_in.")
        if not os.path.exists(path_in):
            raise FileNotFoundError(f"No existe el archivo: {path_in}")
        gdf_in = gpd.read_file(path_in, layer=layer_in)
        log(f"Insumo leído: {len(gdf_in):,} de '{layer_in}'.")

    gdf_anot, metricas = analisis_riesgo_original(gdf_in)

    if gpkg_salida is None:
        gpkg_salida = Path(OUTPUT_DIR) / "M13_Resultados_v3_1.gpkg"

    exportar_geopackage_m13_core(gdf_anot, metricas, gpkg_salida)

    try:
        base_dir = Path(OUTPUT_DIR) / "tablas"
        base_dir.mkdir(parents=True, exist_ok=True)
        if 'df_priorizacion' in metricas and not metricas['df_priorizacion'].empty:
            metricas['df_priorizacion'].to_csv(base_dir / "M13_01_Priorizacion_Completa.csv", index=False, encoding='utf-8-sig')
        if 'df_cuellos' in metricas and not metricas['df_cuellos'].empty:
            metricas['df_cuellos'].to_csv(base_dir / "M13_02_Cuellos_Hidraulicos.csv", index=False, encoding='utf-8-sig')
        if 'df_hotspots' in metricas and not metricas['df_hotspots'].empty:
            metricas['df_hotspots'].to_csv(base_dir / "M13_03_Hotspots_Subcuencas.csv", index=False, encoding='utf-8-sig')
        df_res_sub = resumen_riesgo_por_subcuenca(gdf_anot)
        if not df_res_sub.empty:
            df_res_sub.to_csv(base_dir / "M13_04_Resumen_Riesgo_por_Subcuenca.csv", index=False, encoding='utf-8-sig')
        log("✓ Tablas ejecutivas del bloque original exportadas.")
    except Exception as e:
        log(f"⚠ No se exportaron tablas ejecutivas del bloque original: {e}", 'WARN')

    return gdf_anot, metricas


# ═══════════════════════════════════════════════════════════════════
# VISUALIZACIONES (M13 ORIGINAL)
# ═══════════════════════════════════════════════════════════════════

def visualizar_red_priorizacion(G: nx.DiGraph, df_prior: pd.DataFrame, carpetas: dict) -> None:
    """
    Dibuja red de priorización a nivel grafo (layout genérico).
    No requiere geometría espacial; usa spring_layout.
    Colorea por 'prioridad' si existe, si no por cuartiles de 'score_priorizacion'.
    """
    try:
        out = Path(carpetas['graficas'])
        out.mkdir(parents=True, exist_ok=True)
        plt.figure(figsize=(14, 10))
        # Layout reproducible
        pos = nx.spring_layout(G, seed=1729, k=None)
        
        # Preparar atributos de color
        color_map = []
        size_map = []
        # Mapear prioridades
        prioridad_map = {}
        if isinstance(df_prior, pd.DataFrame) and 'link_id' in df_prior.columns:
            if 'prioridad' in df_prior.columns:
                prioridad_map = dict(zip(df_prior['link_id'].astype(int), df_prior['prioridad']))
            elif 'score_priorizacion' in df_prior.columns:
                # Construir pseudo-prioridad por cuartiles
                s = df_prior[['link_id','score_priorizacion']].dropna()
                q = s['score_priorizacion'].quantile([0.2,0.4,0.6,0.8]).to_list()
                def _to_prio(v):
                    if v >= q[3]: return 'CRÍTICA'
                    if v >= q[2]: return 'MUY ALTA'
                    if v >= q[1]: return 'ALTA'
                    if v >= q[0]: return 'MEDIA'
                    return 'BAJA'
                prioridad_map = {int(r.link_id): _to_prio(r.score_priorizacion) for r in s.itertuples()}
        
        for n in G.nodes():
            pr = prioridad_map.get(int(n), 'MEDIA')
            color_map.append(COLORES_PRIORIDAD.get(pr, '#B0B0B0'))
            size_map.append(50 if pr in ('BAJA','MEDIA') else (90 if pr=='ALTA' else (120 if pr=='MUY ALTA' else 160)))
        
        nx.draw_networkx_edges(G, pos, alpha=0.15, width=0.8)
        nx.draw_networkx_nodes(G, pos, node_color=color_map, node_size=size_map, linewidths=0.0)
        plt.title('Red de Prioridades (vista topológica genérica)')
        plt.axis('off')
        out_png = out / 'M13_VIZ_Red_Priorizacion.png'
        plt.savefig(out_png, dpi=300, bbox_inches='tight')
        plt.close()
        log(f"  ✓ {out_png.name}")
    except Exception as e:
        log(f"⚠ visualizar_red_priorizacion: {e}", 'WARN')


def visualizar_comparacion_M10_M13(df_prior: pd.DataFrame, carpetas: dict) -> None:
    """
    Comparación simple M10 vs M13 si están las columnas:
      - M10_score, M10_prioridad (opcionales)
      - score_priorizacion, prioridad (M13)
    Si faltan columnas M10, genera solo histograma del score M13.
    """
    try:
        out = Path(carpetas['graficas'])
        out.mkdir(parents=True, exist_ok=True)
        plt.figure(figsize=(12, 6))
        
        have_m10 = isinstance(df_prior, pd.DataFrame) and 'M10_score' in df_prior.columns
        have_m13 = isinstance(df_prior, pd.DataFrame) and 'score_priorizacion' in df_prior.columns
        
        if have_m13:
            plt.hist(df_prior['score_priorizacion'].dropna(), bins=50, alpha=0.6, label='M13 score', edgecolor='black')
        if have_m10:
            plt.hist(df_prior['M10_score'].dropna(), bins=50, alpha=0.6, label='M10 score', edgecolor='black')
        
        plt.xlabel('Score')
        plt.ylabel('Frecuencia')
        plt.title('Distribución de Scores (M10 vs M13)')
        plt.legend()
        plt.grid(alpha=0.3)
        out_png = Path(carpetas['graficas']) / 'M13_VIZ_Comparacion_M10_M13.png'
        plt.savefig(out_png, dpi=300, bbox_inches='tight')
        plt.close()
        log(f"  ✓ {out_png.name}")
    except Exception as e:
        log(f"⚠ visualizar_comparacion_M10_M13: {e}", 'WARN')


def visualizar_distribucion_prioridades(df_prior: pd.DataFrame, carpetas: dict) -> None:
    """
    Barras de número de elementos por 'prioridad'.
    Si no existe la columna, se construye por cuartiles de score_priorizacion.
    """
    try:
        out = Path(carpetas['graficas'])
        out.mkdir(parents=True, exist_ok=True)
        df = df_prior.copy()
        if 'prioridad' not in df.columns:
            if 'score_priorizacion' in df.columns:
                s = df[['score_priorizacion']].dropna()
                q = s['score_priorizacion'].quantile([0.2,0.4,0.6,0.8]).to_list()
                def _to_prio(v):
                    if v >= q[3]: return 'CRÍTICA'
                    if v >= q[2]: return 'MUY ALTA'
                    if v >= q[1]: return 'ALTA'
                    if v >= q[0]: return 'MEDIA'
                    return 'BAJA'
                df['prioridad'] = df['score_priorizacion'].apply(_to_prio)
            else:
                df['prioridad'] = 'MEDIA'
        
        orden = ['CRÍTICA','MUY ALTA','ALTA','MEDIA','BAJA']
        cnt = df['prioridad'].value_counts().reindex(orden).fillna(0).astype(int)
        
        plt.figure(figsize=(10,5))
        colors = [COLORES_PRIORIDAD.get(k, '#B0B0B0') for k in orden]
        plt.bar(orden, cnt.values, color=colors, edgecolor='black')
        plt.title('Distribución de Prioridades (M13)')
        plt.xlabel('Prioridad')
        plt.ylabel('Número de segmentos')
        for i, v in enumerate(cnt.values):
            plt.text(i, v, str(v), ha='center', va='bottom', fontsize=10)
        plt.grid(axis='y', alpha=0.3)
        out_png = Path(carpetas['graficas']) / 'M13_VIZ_Distribucion_Prioridades.png'
        plt.savefig(out_png, dpi=300, bbox_inches='tight')
        plt.close()
        log(f"  ✓ {out_png.name}")
    except Exception as e:
        log(f"⚠ visualizar_distribucion_prioridades: {e}", 'WARN')


def exportar_resultados(G: nx.DiGraph, metricas: dict, carpetas: dict) -> None:
    """
    Exporta resultados ejecutivos mínimos del bloque original:
    - GML de grafo de riesgo
    - CSV de priorización (si existe)
    - TXT resumen corto
    """
    try:
        # GML
        graf_dir = Path(carpetas['grafos'])
        graf_dir.mkdir(parents=True, exist_ok=True)
        gml_path = graf_dir / "M13_Grafo_Riesgo.gml"
        nx.write_gml(G, str(gml_path))
        log(f"  ✓ GML exportado: {gml_path.name}")
    except Exception as e:
        log(f"⚠ No se pudo exportar GML: {e}", 'WARN')
    
    try:
        tabs = Path(carpetas['tablas'])
        tabs.mkdir(parents=True, exist_ok=True)
        if 'df_priorizacion' in metricas and isinstance(metricas['df_priorizacion'], pd.DataFrame) and not metricas['df_priorizacion'].empty:
            out_csv = tabs / "M13_Priorizacion_Core.csv"
            metricas['df_priorizacion'].to_csv(out_csv, index=False, encoding='utf-8-sig')
            log(f"  ✓ {out_csv.name}")
    except Exception as e:
        log(f"⚠ No se exportó CSV de priorización: {e}", 'WARN')
    
    try:
        resumen = Path(carpetas['raiz']) / "M13_00_RESUMEN_EJECUTIVO.txt"
        with open(resumen, 'w', encoding='utf-8') as f:
            f.write("M13 v3.2.0 – Resumen Ejecutivo\n")
            f.write("="*50 + "\n\n")
            f.write(f"Versión: {VERSION}\n")
            f.write(f"Fecha ejecución: {time.strftime('%Y-%m-%d %H:%M:%S')}\n\n")
            
            if 'df_priorizacion' in metricas and isinstance(metricas['df_priorizacion'], pd.DataFrame):
                dfp = metricas['df_priorizacion']
                f.write(f"Total en priorización: {len(dfp)}\n")
                if 'score_priorizacion' in dfp.columns:
                    f.write(f"Score (p95): {np.nanpercentile(dfp['score_priorizacion'],95):.3f}\n")
            if 'df_cuellos' in metricas and isinstance(metricas['df_cuellos'], pd.DataFrame):
                f.write(f"Cuellos hidráulicos detectados: {len(metricas['df_cuellos'])}\n")
            if 'grupos_sincronicos' in metricas:
                try:
                    f.write(f"Grupos sincrónicos: {len(metricas['grupos_sincronicos'])}\n")
                except Exception:
                    pass
            
            f.write("\nNOTA v3.2.0:\n")
            f.write("- Se implementó ID_SUBRAMA_ORD (subárboles por orden)\n")
            f.write("- Filtros por orden en pares funcionales\n")
            f.write("- Reducción estimada 70-80% de pares inter-subrama\n")
        log(f"  ✓ {resumen.name}")
    except Exception as e:
        log(f"⚠ No se escribió resumen ejecutivo: {e}", 'WARN')

# ═══════════════════════════════════════════════════════════════════
# MAIN - INTEGRACIÓN COMPLETA v3.2.0
# FASE 1: Grafos funcionales por orden (M13E)
# FASE 2: Análisis multi-capa (pseudo-multiplex)
# FASE 3-8: Análisis de riesgo original
# ═══════════════════════════════════════════════════════════════════

def main():
    """
    Orquesta el análisis completo M13 v3.2.0_MULTILAYER_ORD
    
    CAMBIOS v3.2.0:
    ---------------
    ✓ ID_SUBRAMA_ORD: Subárboles jerárquicos por orden de Strahler
    ✓ Filtro por orden en pares funcionales (intra-subsub e inter-subrama)
    ✓ Inter-subrama compara solo entre diferentes ID_SUBRAMA_ORD del mismo orden
    ✓ Resolución de conflictos: k máximo + distancia mínima al tronco
    ✓ Reducción 70-80% de combinaciones en inter-subrama
    
    FASES:
    ------
    FASE 0: Setup y configuración
    FASE 1: Carga y etiquetado jerárquico (ID_SUBRAMA_ORD)
    FASE 1.2: Grafos funcionales M13E (filtrados por orden)
    FASE 2: Análisis multi-capa (pseudo-multiplex)
    FASE 3-8: Análisis de riesgo original (M13 v3.1)
    FASE 9: Exportación y visualizaciones finales
    """
    print("\n" + "="*70)
    print("MÓDULO 13 - ANÁLISIS TOPOLÓGICO-HIDROLÓGICO ESPECIALIZADO")
    print(f"Versión {VERSION}")
    print("="*70)
    print("NUEVA FUNCIONALIDAD v3.2.0:")
    print("  ✓ Subárboles jerárquicos por orden (ID_SUBRAMA_ORD)")
    print("  ✓ Filtros por orden en grafos funcionales")
    print("  ✓ Reducción ~70-80% de pares inter-subrama")
    print("  ✓ Tiempo estimado: 1-3 horas (vs 9-12h anterior)")
    print("="*70 + "\n")
    
    t0 = time.time()
    try:
        # ═════════════════════════════════════════════════════════════
        # FASE 0: Setup
        # ═════════════════════════════════════════════════════════════
        log("FASE 0: Configuración", 'START')
        carpetas = crear_estructura_carpetas()
        
        # ═════════════════════════════════════════════════════════════
        # FASE 1: Carga y etiquetado jerárquico
        # ═════════════════════════════════════════════════════════════
        log("FASE 1: Carga de datos", 'START')
        if not os.path.exists(GPKG_INPUT):
            log(f"ERROR: No se encuentra {GPKG_INPUT}", 'ERROR')
            return 1
        
        gdf = gpd.read_file(GPKG_INPUT, layer=LAYER_INPUT)
        log(f"Datos cargados: {len(gdf):,} segmentos")

        # Integridad mínima de columnas
        req_cols = [
            'link_id','downstream','geometry','CVE_SUBCUE','order',  # NUEVO: order requerido
            'FS_1h','ratio_Qpico_Qbf_1h','Qbf_m3s','A_topo_up_m2',
            'Tc_min_local','Tc_h_accumulated','Q_out_m3s_topo_1h_accumulated',
            'Nivel_Criticidad','ID_RAMA'
        ]
        faltantes = [c for c in req_cols if c not in gdf.columns]
        if faltantes:
            log(f"⚠ Columnas faltantes detectadas: {faltantes}", 'WARN')
            for c in faltantes:
                gdf[c] = np.nan

        # ═════════════════════════════════════════════════════════════
        # FASE 1.2: Etiquetado jerárquico + Grafos Funcionales (M13E)
        # ═════════════════════════════════════════════════════════════
        log("FASE 1.2: Etiquetado jerárquico (subramas/ID_SUBRAMA_ORD/subsubramas)", 'START')
        log("  → Generando ID_SUBRAMA, ID_SUBRAMA_ORD, ID_SUBSUBRAMA...")
        
        gdf = label_subbranches(gdf)  # Ahora incluye ID_SUBRAMA_ORD internamente
        
        # Verificar que ID_SUBRAMA_ORD se generó correctamente
        if 'ID_SUBRAMA_ORD' in gdf.columns:
            n_unique_ord = gdf['ID_SUBRAMA_ORD'].nunique()
            log(f"  ✓ ID_SUBRAMA_ORD: {n_unique_ord} subárboles jerárquicos por orden")
        else:
            log("  ⚠ ID_SUBRAMA_ORD no fue generado", 'WARN')
        
        # Añadir midpoints
        gdf = add_midpoints(gdf)

        # Grafo de flujo simple
        log("  → Construyendo grafo de flujo...")
        G_flow = build_flow_graph(gdf)
        log(f"  ✓ Grafo de flujo: {G_flow.number_of_nodes()} nodos, {G_flow.number_of_edges()} aristas")

        # Capas funcionales por atributo (FILTRADAS POR ORDEN v3.2.0)
        log("  → Construyendo capas funcionales (filtradas por orden)...")
        t1_capas = time.time()
        capas_func = build_functional_layers(gdf, G_flow)
        dt_capas = (time.time() - t1_capas) / 60.0
        log(f"  ✓ Capas funcionales creadas en {dt_capas:.1f} minutos")

        # Exportar estructura de flujo y capas funcionales
        gpkg_base = Path(OUTPUT_DIR) / "M13_Resultados_v3_2_0.gpkg"
        log("  → Exportando capas M13E_* a GPKG...")
        export_flow_and_functional_layers(gdf, G_flow, capas_func, gpkg_base)
        log(f"  ✓ Capas M13E_* exportadas a: {gpkg_base.name}")

        # ═════════════════════════════════════════════════════════════
        # FASE 2: ANÁLISIS MULTI-CAPA (Pseudo-Multiplex)
        # ═════════════════════════════════════════════════════════════
        log("\nFASE 2: Análisis Multi-Capa (Pseudo-Multiplex)", 'START')
        
        t2_multilayer = time.time()
        df_multilayer = compute_multilayer_metrics(gdf, G_flow, capas_func)
        dt_multilayer = (time.time() - t2_multilayer) / 60.0
        log(f"  ✓ Análisis multi-capa completado en {dt_multilayer:.1f} minutos")
        
        # Exportar resultados multi-capa
        export_multilayer_results(df_multilayer, gdf, gpkg_base)
        
        # Visualizaciones multi-capa
        visualizar_multilayer_analysis(df_multilayer, carpetas)

        # ═════════════════════════════════════════════════════════════
        # FASE 3-8: ANÁLISIS DE RIESGO ORIGINAL (M13 v3.1)
        # ═════════════════════════════════════════════════════════════
        log("\nFASE 3-8: Análisis de Riesgo (M13 Original)", 'START')
        
        # FASE 3: Construcción de grafos ponderados
        log("FASE 3: Construcción de grafos ponderados", 'START')
        G_riesgo   = construir_grafo_hidrologico(gdf, tipo_peso='riesgo')
        G_temporal = construir_grafo_hidrologico(gdf, tipo_peso='temporal')
        log(f"  ✓ G_riesgo: {G_riesgo.number_of_nodes()} nodos, {G_riesgo.number_of_edges()} aristas")
        log(f"  ✓ G_temporal: {G_temporal.number_of_nodes()} nodos, {G_temporal.number_of_edges()} aristas")
        
        # FASE 4: Métricas topológicas base
        log("FASE 4: Métricas topológicas", 'START')
        metricas = calcular_metricas_topologicas_base(G_riesgo)
        log(f"  ✓ Betweenness topológico calculado")
        log(f"  ✓ PageRank topológico calculado")
        
        # FASE 5: Análisis hidrológico especializado
        log("FASE 5: Análisis hidrológico especializado", 'START')
        metricas['betweenness_riesgo']   = calcular_betweenness_de_riesgo(G_riesgo)
        metricas['pagerank_propagacion'] = calcular_pagerank_de_propagacion(G_riesgo)
        metricas['df_cuellos']           = identificar_cuellos_hidraulicos(G_riesgo, metricas)
        log(f"  ✓ Cuellos hidráulicos: {len(metricas['df_cuellos'])} identificados")
        
        # FASE 6: Análisis temporal
        log("FASE 6: Análisis temporal", 'START')
        metricas['grupos_sincronicos'] = identificar_grupos_sincronicos(
            G_riesgo, ventana_tc=UMBRALES.get('SYNC_WINDOW', 0.5)
        )
        log(f"  ✓ Grupos sincrónicos: {len(metricas['grupos_sincronicos'])} identificados")
        
        # Propagación desde top 3 cuellos
        top_criticos = metricas['df_cuellos'].head(3)['link_id'].tolist() if len(metricas['df_cuellos']) else []
        propagaciones = {}
        for nodo in top_criticos:
            df_prop = analizar_propagacion_temporal(G_temporal, nodo)
            if len(df_prop) > 0:
                propagaciones[nodo] = df_prop
                log(f"  → Propagación desde {nodo}: {len(df_prop)} nodos afectados")
        metricas['propagaciones'] = propagaciones
        
        # FASE 7: Priorización
        log("FASE 7: Priorización", 'START')
        metricas['df_priorizacion'] = calcular_score_priorizacion(G_riesgo, metricas)
        metricas['df_hotspots']     = analizar_hotspots_espaciales(G_riesgo, gdf)
        log(f"  ✓ Priorización: {len(metricas['df_priorizacion'])} nodos clasificados")
        log(f"  ✓ Hotspots: {len(metricas['df_hotspots'])} subcuencas analizadas")
        
        # ═════════════════════════════════════════════════════════════
        # FASE 8: Visualizaciones
        # ═════════════════════════════════════════════════════════════
        log("FASE 8: Visualizaciones", 'START')
        try:
            visualizar_red_priorizacion(G_riesgo, metricas['df_priorizacion'], carpetas)
            visualizar_comparacion_M10_M13(metricas['df_priorizacion'], carpetas)
            visualizar_distribucion_prioridades(metricas['df_priorizacion'], carpetas)
        except Exception as e:
            log(f"⚠ Error en FASE 8 (visualizaciones): {e}", 'WARN')
        
        # ═════════════════════════════════════════════════════════════
        # FASE 9: Exportación final
        # ═════════════════════════════════════════════════════════════
        log("FASE 9: Exportación final", 'START')
        exportar_resultados(G_riesgo, metricas, carpetas)
        
        # ═════════════════════════════════════════════════════════════
        # RESUMEN FINAL
        # ═════════════════════════════════════════════════════════════
        dt_min = (time.time() - t0) / 60.0
        print("\n" + "="*70)
        print("✓ MÓDULO 13 v3.2.0_MULTILAYER_ORD COMPLETADO EXITOSAMENTE")
        print("="*70)
        print(f"Tiempo de ejecución total: {dt_min:.2f} minutos ({dt_min/60:.1f} horas)")
        print(f"\nResultados en: {carpetas['raiz']}")
        
        try:
            n_csv = len(list(carpetas['tablas'].glob('*.csv')))
            n_png = len(list(carpetas['graficas'].glob('*.png')))
        except Exception:
            n_csv, n_png = 0, 0
        
        print(f"\n📊 OUTPUTS GENERADOS:")
        print(f"  - Tablas CSV: {n_csv} archivos")
        print(f"  - Gráficas PNG: {n_png} imágenes")
        print(f"  - GPKG principal: {gpkg_base.name}")
        
        print("\n📋 ARCHIVOS CLAVE:")
        print("  GRAFOS FUNCIONALES (M13E):")
        print("    - M13E_Aristas_Flow (estructura de flujo)")
        print("    - M13E_Nodos_PuntoMedio (con ID_SUBRAMA_ORD)")
        print("    - M13E_SyncTc_* (sincronía temporal por orden)")
        print("    - M13E_attr_Q_* (afinidad hidráulica por orden)")
        
        print("\n  ANÁLISIS MULTI-CAPA:")
        print("    - M13_SUPERCRITICOS_MultiCapa.csv (nodos super-críticos)")
        print("    - M13_PARETO_MultiCapa.csv (frente de Pareto)")
        print("    - M13_MultiLayer_*.png (visualizaciones)")
        print("    - M13_Nodos_Multiplex (capa GPKG con métricas)")
        
        print("\n  ANÁLISIS DE RIESGO:")
        print("    - M13_Priorizacion_Core.csv (rankings)")
        print("    - M13_Cuellos_Hidraulicos (capa GPKG)")
        print("    - M13_Hotspots_Subcuencas (capa GPKG)")
        print("    - M13_Grafo_Riesgo.gml (exportación NetworkX)")
        
        print("\n📝 REVISA: M13_00_RESUMEN_EJECUTIVO.txt")
        
        print("\n" + "="*70)
        print("NOTAS v3.2.0:")
        print("  ✓ Grafos funcionales filtrados por orden de Strahler")
        print("  ✓ Inter-subrama conecta solo entre diferentes ID_SUBRAMA_ORD")
        print("  ✓ Reducción ~70-80% en combinaciones vs v3.1.5")
        print("  ✓ Tiempo esperado: 1-3h (vs 9-12h anterior)")
        print("="*70 + "\n")
        
        # Estadísticas adicionales
        if 'ID_SUBRAMA_ORD' in gdf.columns:
            print("📊 ESTADÍSTICAS ID_SUBRAMA_ORD:")
            order_counts = gdf.groupby('order')['ID_SUBRAMA_ORD'].nunique()
            for orden, n_subramas in order_counts.items():
                print(f"  - Orden {int(orden)}: {n_subramas} subárboles")
            print()
        
        # Resumen de pares funcionales
        print("📊 RESUMEN DE CONEXIONES FUNCIONALES:")
        for layer_name, gdf_layer in capas_func.items():
            if len(gdf_layer) > 0:
                print(f"  - {layer_name}: {len(gdf_layer):,} pares")
        print()
        
    except Exception as e:
        log(f"ERROR CRÍTICO: {str(e)}", 'ERROR')
        import traceback
        traceback.print_exc()
        return 1
    
    return 0


if __name__ == "__main__":
    sys.exit(main())
