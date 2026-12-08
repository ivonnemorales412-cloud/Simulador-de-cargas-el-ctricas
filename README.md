# Simulador de cargas eléctricas puntuales (lenguaje C)

**Asignatura:** Mecánica y Electromagnetismo · **Proyecto final – Tercer parcial**
**Integrantes:** Morales_Morales_Ivonne · **Grupo:** 2CV2

## Descripción
Programa de consola en C que analiza un sistema de cargas puntuales en **1D** o **2D**: calcula
distancias, fuerzas individuales (ley de Coulomb), fuerza neta (superposición vectorial) y el campo
eléctrico total en al menos tres puntos. Genera gráficas en archivos **SVG** (cargas con signo,
fuerzas, vectores de campo, líneas de campo y mapa de intensidad |E| en 2D).

Modelo: `F = k|q1q2|/r²`, `E = k|q|/r²`, `F = qE`, con `k = 8.99×10⁹ N·m²/C²`.
La dirección considera el signo: cargas del mismo signo se repelen, de signo opuesto se atraen.

## Lenguaje y librerías
C estándar (C99) con `math.h`. **Sin librerías externas.** Probado con gcc.

## Compilación
```bash
gcc -O2 -Wall -Wextra -o simulador simulador.c -lm     # o simplemente:  make
```
(Windows con MinGW: `gcc -O2 -o simulador.exe simulador.c -lm`)

## Ejecución
```bash
./simulador              # modo interactivo
./simulador --caso 1     # caso 1 (1D)      -> caso1_fuerzas.svg, caso1_campo.svg
./simulador --caso 2     # caso 2 (2D)      -> caso2_fuerzas.svg, caso2_campo.svg
./simulador --caso 3     # caso 3 (2D)      -> caso3_fuerzas.svg, caso3_campo.svg
make casos               # compila y ejecuta los tres casos seguidos
```
Abre los `.svg` generados en un navegador.

## Casos de prueba incluidos (`--caso N`)
| Caso | Dim. | Cargas | Fuerza sobre | Puntos de campo |
|------|------|--------|--------------|-----------------|
| 1 | 1D | q1=+3 µC (0), q2=−2 µC (0.30 m), q3=+4 µC (0.50 m) | q1 | 0.15, 0.40 y −0.20 m |
| 2 | 2D | q1=+4 µC (0,0), q2=−3 µC (0.4,0), q3=+2 µC (0,0.3) m (triángulo 3-4-5) | q1 | (0.2,0.2), (0.4,0.3), (−0.2,−0.2) m |
| 3 | 2D | Dipolo q1=+5 µC (0,0) y q2=−5 µC (0.6,0), más q3=+2 µC (0.3,0.4) y q4=−1 µC (0.3,−0.4) m | q3 | (0.3,0) punto medio del dipolo, (0.3,0.2), (−0.3,0.2), (0.9,−0.2) m |

El caso 3 es distinto del 2: usa 4 cargas, calcula la fuerza sobre otra carga (q3) y evalúa el campo
en 4 puntos con posiciones relativas distintas (centro del dipolo, eje de simetría y exteriores).
Resultado del caso 3: `F neta sobre q3 = (0.43152, −0.0280937) N`, `|F| = 0.432434 N`, ángulo `356.275°`.

## Ejemplo de uso (modo interactivo, 2D)
1. Dimensión `2`; unidad de carga `uC`; longitud `m`.
2. 3 cargas: `q1 = +4 uC (0, 0)`, `q2 = -3 uC (0.4, 0)`, `q3 = +2 uC (0, 0.3)`.
3. 3 puntos: `(0.2, 0.2)`, `(0.4, 0.3)`, `(-0.2, -0.2)`.
4. Carga elegida `q1` → `F neta = (0.67425, -0.799111) N`, `|F| = 1.04556 N`, ángulo `310.156°`.

## Validaciones
Entradas numéricas y finitas (acepta coma decimal) · carga distinta de cero · mínimo 2 cargas (1D)
y 3 (2D) · mínimo 3 puntos · no se permiten dos cargas en la misma posición · no se calcula el campo
en la posición de una carga · una carga no ejerce fuerza sobre sí misma · nombres únicos.

## Estructura
`simulador.c` (código completo) · `Makefile` · `README.md` · `evidencia/` (salidas de consola `.txt`,
SVG y PNG de los 3 casos). No se incluye ningún ejecutable: se compila en el equipo de quien lo pruebe.

## Sistema operativo y pruebas
Compilado y probado en **Linux (Ubuntu 24.04, gcc 13)**. En Windows se compila con MinGW (ver arriba);
ahí algunos números salen con exponente de 3 dígitos (`e+011`), solo es formato de impresión.

## Visualización de los SVG
Abrir en un navegador (Chrome/Firefox/Edge). Las etiquetas usan texto con halo blanco hecho con dos
elementos `<text>`, por lo que se leen igual en navegadores, Inkscape o al convertir a PDF/PNG.

## Herramientas de IA utilizadas
>
- **Claude (Anthropic)**: apoyo para estructurar el programa, depurar errores de compilación, corregir la
  generación de los SVG (etiquetas que no se veían en algunos visores) y redactar este README.
- Todo el código fue revisado, compilado y ejecutado; las fuerzas y campos de los tres
  casos se verificaron a mano (ley de Coulomb, superposición vectorial) y con la comprobación `F = qE`
  que imprime el propio programa.

