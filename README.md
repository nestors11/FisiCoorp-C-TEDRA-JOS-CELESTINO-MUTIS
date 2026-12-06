# FisiCoorp · ¿El camino más corto es realmente el más rápido?

Experimento computacional de la braquistócrona para la Cátedra José Celestino Mutis. El modelo estudia partículas puntuales que parten del reposo y se deslizan por guías ideales sin rozamiento. Incluye una carrera controlada, búsqueda ciega por polilíneas y comparación posterior con la cicloide.

## Reproducir

Desde la raíz del repositorio, con Python 3.12:

    python3 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python -m unittest discover -s tests -v
    .venv/bin/python main.py all

Puedes ejecutar por separado simulate, validate y analyze. Los comandos funcionan en CPU y no requieren credenciales. all regenera y valida los archivos incluidos, con tres inicializaciones deterministas por malla y geometría.

## Resultados incluidos

- [race.csv](output/data/race.csv) registra posición, velocidad, energía y llegada en tiempo físico común.
- [results.json](output/data/results.json) guarda parámetros, versiones, diagnósticos de optimización y comparaciones analíticas.
- [tracks.npz](output/data/tracks.npz) conserva guías, muestras temporales, geometrías refinadas e historial de iteraciones aceptadas.
- [Carrera](output/figures/carrera.png) y [refinamiento](output/figures/validacion.png) muestran las gráficas.
- [Informe de validación](output/validacion.md) documenta los resultados, las comprobaciones y su alcance.

En el caso principal, la guía de descenso pronunciado tarda 1,161676 s frente a 1,303436 s de la recta. La búsqueda de 80 tramos se acerca al tiempo analítico de la cicloide con un error relativo de 0,001431 %. Los resultados se limitan al modelo ideal y a las geometrías ensayadas.
