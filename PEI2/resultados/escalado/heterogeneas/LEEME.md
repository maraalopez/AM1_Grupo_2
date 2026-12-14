# Curva S(p) con orbitas homogeneas y heterogeneas (GBS, mismo ordenador)

Mide, en una sola ejecucion y con la misma cola dinamica, el escalado con p sesiones del MCP de GMAT:
- hom: 16 orbitas (inc 0-90 deg, paso 6) a 5 d, sin parada. Coste casi igual: solo se mide el escalado.
- het: las mismas 16 orbitas a 40 d con parada por choque (1738.2 km). Cuestan distinto: carga desigual.
- Opcional (--largas): en het, la cola "largas primero".

Orbitas: copiadas de 09_escalado (Ladis, 6-dic-2026). Solo se usan los .script de GBS.

Ejecutar en PowerShell (rutas absolutas; el entorno virtual esta en C:\src\GMAT-mcp):

    cd "D:\Escritorio\MUSE\Mates\AM1_Grupo_2\PEI2"
    $py = "C:\src\GMAT-mcp\.venv\Scripts\python.exe"
    $env:GMAT_MCP_CONFIG = "resultados\escalado\heterogeneas\profiles.local.toml"
    & $py resultados\escalado\heterogeneas\escalado_heterogeneo.py --rep 1

profiles.local.toml (esta carpeta) es la config de tu GMAT con max_sessions = 12 (la normal admite 4);
esta en .gitignore. Con --rep 1 tarda unos 20 min (con --largas, unos 17 min mas). Mejor con el portatil enchufado y sin
otros programas; para la medida final, --rep 3. Resultados en resultados\ (crudo.csv, tareas.csv,
tabla_*.csv, ficha.json, escalado_hom_vs_het.png).
