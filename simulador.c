/*
 * simulador.c -- Simulador de cargas eléctricas puntuales, fuerzas y campo eléctrico
 * Mecánica y Electromagnetismo · Proyecto final (tercer parcial)
 *
 * Modelo físico (ley de Coulomb + principio de superposición):
 *   F = k|q1 q2| / r^2          E = k|q| / r^2          F = qE
 *   Fuerza sobre i debida a j (vectorial):  F_ij = k qi qj (ri - rj) / |ri - rj|^3
 *       qi*qj > 0 -> el vector se aleja de j (repulsión)
 *       qi*qj < 0 -> el vector apunta hacia j (atracción)
 *   Campo en P debido a j:                  E_j(P) = k qj (P - rj) / |P - rj|^3
 *   Superposición:  F_neta = suma_j F_ij ,  E_total = suma_j E_j(P)
 *
 * Todo se calcula internamente en unidades SI (C, m, N, N/C).
 * Las gráficas se generan como archivos SVG (se abren en cualquier navegador).
 *
 * Compilar:  gcc -O2 -Wall -Wextra -o simulador simulador.c -lm
 * Ejecutar:  ./simulador            (modo interactivo)
 *            ./simulador --caso 1   (casos de prueba 1, 2 o 3 del proyecto)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdarg.h>
#include <ctype.h>
#ifdef _WIN32
#include <windows.h>
#endif

#define K        8.99e9      /* N m^2 / C^2 (valor indicado en el proyecto) */
#define MAXQ     20
#define MAXP     20
#define EPS_POS  1e-12       /* tolerancia (m) para decir que dos posiciones coinciden */
#define PI       3.14159265358979323846

/* ------------------------------------------------------------------ tipos */
typedef struct { char nombre[24]; double q, x, y; } Carga;       /* SI: C, m  */
typedef struct { double x, y; } Punto;                            /* SI: m     */
typedef struct {                                                  /* F de j sobre i */
    int origen; double r, mag; int repulsiva; double fx, fy;
} Fuerza;
typedef struct { double ex, ey, mag, ang; int nulo; } Vec;        /* resultante */

/* ---------------------------------------------------------------- unidades */
static const char  *UQ_N[] = {"C", "mC", "uC", "nC", "pC"};
static const double UQ_F[] = {1.0, 1e-3, 1e-6, 1e-9, 1e-12};
static const char  *UL_N[] = {"m", "cm", "mm"};
static const double UL_F[] = {1.0, 1e-2, 1e-3};

/* ======================================================== ENTRADA / VALIDACIÓN */
static void leer_linea(const char *prompt, char *buf, size_t n)
{
    printf("%s", prompt);
    fflush(stdout);
    if (!fgets(buf, (int)n, stdin)) { printf("\nFin de la entrada.\n"); exit(1); }
    buf[strcspn(buf, "\r\n")] = 0;
}

/* Lee un número real finito; repite hasta que la entrada sea válida. */
static double leer_double(const char *prompt)
{
    char buf[128];
    for (;;) {
        leer_linea(prompt, buf, sizeof buf);
        for (char *p = buf; *p; p++) if (*p == ',') *p = '.';   /* acepta coma decimal */
        char *fin;
        double v = strtod(buf, &fin);
        if (fin == buf) { printf("  Entrada inválida: escriba un número.\n"); continue; }
        while (isspace((unsigned char)*fin)) fin++;
        if (*fin != 0 || !isfinite(v)) { printf("  Entrada inválida: escriba un número finito.\n"); continue; }
        return v;
    }
}

static int leer_entero(const char *prompt, int lo, int hi)
{
    char buf[64];
    for (;;) {
        leer_linea(prompt, buf, sizeof buf);
        char *fin;
        long v = strtol(buf, &fin, 10);
        if (fin == buf || *fin != 0 || v < lo || v > hi) {
            printf("  Escriba un entero entre %d y %d.\n", lo, hi);
            continue;
        }
        return (int)v;
    }
}

static int si_no(const char *prompt)
{
    char buf[16];
    for (;;) {
        leer_linea(prompt, buf, sizeof buf);
        if (buf[0] == 's' || buf[0] == 'S') return 1;
        if (buf[0] == 'n' || buf[0] == 'N') return 0;
        printf("  Responda s o n.\n");
    }
}

/* Quita caracteres que romperían el SVG o el nombre de archivo. */
static void limpiar_nombre(char *s)
{
    for (; *s; s++) if (*s == '<' || *s == '>' || *s == '&' || *s == '"' || *s == '\'') *s = '_';
}

static int elegir_unidad(const char *titulo, const char **nombres, int n)
{
    printf("%s\n", titulo);
    for (int i = 0; i < n; i++) printf("  %d) %s\n", i + 1, nombres[i]);
    return leer_entero("Opción: ", 1, n) - 1;
}

static int en_misma_posicion(const Carga *c, int n, double x, double y)
{
    for (int i = 0; i < n; i++)
        if (hypot(c[i].x - x, c[i].y - y) < EPS_POS) return i + 1;
    return 0;
}

/* ================================================================== FÍSICA */
static void resultante(double sx, double sy, double escala, int dim, Vec *v)
{
    double tol = 1e-12 * escala;                 /* nulo por redondeo */
    v->ex = sx; v->ey = sy;
    v->mag = hypot(sx, sy);
    v->nulo = v->mag <= tol;
    if (v->nulo) v->mag = 0.0;
    v->ang = 0.0;
    if (!v->nulo && dim == 2) {
        v->ang = atan2(sy, sx) * 180.0 / PI;
        if (v->ang < 0) v->ang += 360.0;
    }
}

/* Fuerzas que cada carga j != idx ejerce sobre la carga idx. Devuelve cuántas. */
static int fuerzas_sobre(const Carga *c, int n, int idx, Fuerza *out)
{
    int m = 0;
    for (int j = 0; j < n; j++) {
        if (j == idx) continue;                  /* una carga no actúa sobre sí misma */
        double dx = c[idx].x - c[j].x, dy = c[idx].y - c[j].y;
        double r = hypot(dx, dy);
        double mag = K * fabs(c[idx].q * c[j].q) / (r * r);
        int rep = c[idx].q * c[j].q > 0;
        double s = rep ? 1.0 : -1.0;             /* +1 aleja de j, -1 acerca a j */
        out[m].origen = j; out[m].r = r; out[m].mag = mag; out[m].repulsiva = rep;
        out[m].fx = s * mag * dx / r + 0.0;      /* +0.0 evita mostrar "-0" */
        out[m].fy = s * mag * dy / r + 0.0;
        m++;
    }
    return m;
}

/* Campo total en (px,py). Devuelve 0 si el punto coincide con una carga. */
static int campo_en(const Carga *c, int n, double px, double py, int dim, Vec *v)
{
    double sx = 0, sy = 0, emax = 0;
    for (int j = 0; j < n; j++) {
        double dx = px - c[j].x, dy = py - c[j].y;
        double r = hypot(dx, dy);
        if (r < EPS_POS) return 0;
        double r3 = r * r * r;
        double ex = K * c[j].q * dx / r3, ey = K * c[j].q * dy / r3;  /* el signo de q orienta E */
        sx += ex; sy += ey;
        if (hypot(ex, ey) > emax) emax = hypot(ex, ey);
    }
    resultante(sx, sy, emax, dim, v);
    return 1;
}

/* Campo sin comprobaciones, con suavizado (solo para dibujar el mapa). */
static void campo_graf(const Carga *c, int n, double px, double py, double soft, double *ex, double *ey)
{
    double sx = 0, sy = 0;
    for (int j = 0; j < n; j++) {
        double dx = px - c[j].x, dy = py - c[j].y;
        double d = dx * dx + dy * dy + soft * soft;
        double r3 = d * sqrt(d);
        sx += K * c[j].q * dx / r3;
        sy += K * c[j].q * dy / r3;
    }
    *ex = sx; *ey = sy;
}

/* ================================================================ SALIDA TEXTO */
static const char *sentido(const Vec *v)
{
    if (v->nulo) return "nula";
    return v->ex > 0 ? "+x (derecha)" : "-x (izquierda)";
}

static void imprimir_resultados(const Carga *c, int n, int idx, const Fuerza *f, int nf,
                                const Vec *neta, const Punto *p, const Vec *E, int np,
                                int dim, int iul, int iuq)
{
    double fl = UL_F[iul], fq = UQ_F[iuq];
    printf("\n================ SISTEMA DE CARGAS ================\n");
    for (int i = 0; i < n; i++) {
        if (dim == 1) printf("  %-8s q = %+g %s   x = %g %s\n", c[i].nombre, c[i].q / fq, UQ_N[iuq], c[i].x / fl, UL_N[iul]);
        else          printf("  %-8s q = %+g %s   (x, y) = (%g, %g) %s\n", c[i].nombre, c[i].q / fq, UQ_N[iuq], c[i].x / fl, c[i].y / fl, UL_N[iul]);
    }

    printf("\n========= FUERZAS SOBRE %s =========\n", c[idx].nombre);
    for (int k = 0; k < nf; k++) {
        printf("  Debida a %-8s r = %.6g m   |F| = %.6g N   (%s)\n", c[f[k].origen].nombre, f[k].r, f[k].mag,
               f[k].repulsiva ? "repulsiva" : "atractiva");
        if (dim == 2) printf("      componentes: Fx = %+.6g N, Fy = %+.6g N\n", f[k].fx, f[k].fy);
        else          printf("      sentido: %s,  Fx = %+.6g N\n", f[k].fx > 0 ? "+x" : "-x", f[k].fx);
    }
    printf("  ---- FUERZA NETA (suma vectorial) ----\n");
    if (dim == 2) {
        printf("      Fx = %+.6g N, Fy = %+.6g N\n      |F| = %.6g N\n", neta->ex, neta->ey, neta->mag);
        if (neta->nulo) printf("      dirección: indefinida (fuerza neta nula)\n");
        else            printf("      dirección: %.4f grados medidos desde +x\n", neta->ang);
    } else {
        printf("      Fx = %+.6g N,  |F| = %.6g N,  sentido: %s\n", neta->ex, neta->mag, sentido(neta));
    }

    if (np > 0) printf("\n========= CAMPO ELÉCTRICO TOTAL =========\n");
    for (int k = 0; k < np; k++) {
        if (dim == 2) {
            printf("  P%d = (%g, %g) %s :  Ex = %+.6g N/C, Ey = %+.6g N/C, |E| = %.6g N/C", k + 1,
                   p[k].x / fl, p[k].y / fl, UL_N[iul], E[k].ex, E[k].ey, E[k].mag);
            if (E[k].nulo) printf(", dirección indefinida\n"); else printf(", ángulo = %.4f grados\n", E[k].ang);
        } else {
            printf("  P%d = %g %s :  Ex = %+.6g N/C, |E| = %.6g N/C, sentido: %s\n", k + 1,
                   p[k].x / fl, UL_N[iul], E[k].ex, E[k].mag, sentido(&E[k]));
        }
    }
}

/* Verificación cruzada F = qE: campo de las demás cargas en la posición de la elegida. */
static void verificar_FqE(const Carga *c, int n, int idx, const Vec *neta, int dim)
{
    Carga otras[MAXQ]; int m = 0;
    for (int i = 0; i < n; i++) if (i != idx) otras[m++] = c[i];
    Vec e;
    if (!campo_en(otras, m, c[idx].x, c[idx].y, dim, &e)) return;
    printf("\n  Verificación F = qE sobre %s:  qE = (%+.6g, %+.6g) N   vs   F neta = (%+.6g, %+.6g) N\n",
           c[idx].nombre, c[idx].q * e.ex, c[idx].q * e.ey, neta->ex, neta->ey);
}

/* ================================================================ SALIDA SVG */
typedef struct { double xmin, xmax, ymin, ymax, esc, ox, oy; int W, H; } Vista;
#define MARGEN 70.0

static void vista_init(Vista *v, double xmin, double xmax, double ymin, double ymax, int W, int H)
{
    v->xmin = xmin; v->xmax = xmax; v->ymin = ymin; v->ymax = ymax; v->W = W; v->H = H;
    double ex = (W - 2 * MARGEN) / (xmax - xmin), ey = (H - 2 * MARGEN) / (ymax - ymin);
    v->esc = ex < ey ? ex : ey;                  /* misma escala en x e y */
    v->ox = W / 2.0 - v->esc * (xmin + xmax) / 2.0;
    v->oy = H / 2.0 + v->esc * (ymin + ymax) / 2.0;
}
static double SX(const Vista *v, double x) { return v->ox + v->esc * x; }
static double SY(const Vista *v, double y) { return v->oy - v->esc * y; }   /* y hacia arriba */

/* Texto con halo blanco. Se dibuja dos veces (primero el contorno, luego el texto) en vez de usar
 * "paint-order", que muchos visores/conversores (PDF, Inkscape, Word...) no soportan y que hacía que
 * el contorno blanco TAPARA las letras. Así se ve igual en cualquier visor. */
static void svg_texto(FILE *fp, double x, double y, int tam, const char *anchor, int negrita, const char *fmt, ...)
{
    char buf[256];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    const char *peso = negrita ? " font-weight=\"bold\"" : "";
    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"%d\" text-anchor=\"%s\"%s fill=\"white\" stroke=\"white\" "
                "stroke-width=\"3\" stroke-linejoin=\"round\">%s</text>\n", x, y, tam, anchor, peso, buf);
    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"%d\" text-anchor=\"%s\"%s fill=\"black\">%s</text>\n",
            x, y, tam, anchor, peso, buf);
}

static FILE *svg_abrir(const char *nombre, int W, int H, const char *titulo)
{
    FILE *fp = fopen(nombre, "w");
    if (!fp) { printf("  No se pudo crear %s\n", nombre); return NULL; }
    fprintf(fp, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
                "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%d\" height=\"%d\" viewBox=\"0 0 %d %d\" "
                "font-family=\"Arial, Helvetica, 'DejaVu Sans', sans-serif\" fill=\"black\">\n<rect width=\"%d\" height=\"%d\" fill=\"white\"/>\n", W, H, W, H, W, H);
    fprintf(fp, "<text x=\"%d\" y=\"30\" text-anchor=\"middle\" font-size=\"17\" font-weight=\"bold\">%s</text>\n", W / 2, titulo);
    return fp;
}

static void svg_cerrar(FILE *fp) { fprintf(fp, "</svg>\n"); fclose(fp); }

/* Marco con marcas de los ejes (valores en la unidad de longitud elegida). */
static void svg_ejes(FILE *fp, const Vista *v, double fl, const char *ul, int dim)
{
    double x0 = SX(v, v->xmin), x1 = SX(v, v->xmax), y0 = SY(v, v->ymax), y1 = SY(v, v->ymin);
    fprintf(fp, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"none\" stroke=\"#444\"/>\n", x0, y0, x1 - x0, y1 - y0);
    for (int i = 0; i <= 4; i++) {
        double x = v->xmin + (v->xmax - v->xmin) * i / 4.0;
        fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#444\"/>"
                    "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" text-anchor=\"middle\">%.3g</text>\n",
                SX(v, x), y1, SX(v, x), y1 + 5, SX(v, x), y1 + 18, x / fl);
        if (dim == 2) {
            double y = v->ymin + (v->ymax - v->ymin) * i / 4.0;
            fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#444\"/>"
                        "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" text-anchor=\"end\">%.3g</text>\n",
                    x0, SY(v, y), x0 - 5, SY(v, y), x0 - 8, SY(v, y) + 4, y / fl);
        }
    }
    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"13\" text-anchor=\"middle\">x (%s)</text>\n", (x0 + x1) / 2, y1 + 38, ul);
    if (dim == 2)
        fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"13\" text-anchor=\"middle\" transform=\"rotate(-90 %.1f %.1f)\">y (%s)</text>\n",
                x0 - 48, (y0 + y1) / 2, x0 - 48, (y0 + y1) / 2, ul);
}

static void svg_flecha(FILE *fp, double x1, double y1, double x2, double y2, const char *color, double ancho)
{
    double dx = x2 - x1, dy = y2 - y1, L = hypot(dx, dy);
    if (L < 1.0) return;
    double ux = dx / L, uy = dy / L, h = 6 + 2 * ancho, a = h * 0.55;
    double bx = x2 - ux * h, by = y2 - uy * h;                    /* base de la punta */
    fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"%s\" stroke-width=\"%.1f\"/>\n", x1, y1, bx, by, color, ancho);
    fprintf(fp, "<polygon points=\"%.1f,%.1f %.1f,%.1f %.1f,%.1f\" fill=\"%s\"/>\n", x2, y2, bx - uy * a, by + ux * a, bx + uy * a, by - ux * a, color);
}

static void svg_carga(FILE *fp, const Vista *v, const Carga *c, int destacada)
{
    double px = SX(v, c->x), py = SY(v, c->y);
    fprintf(fp, "<circle cx=\"%.1f\" cy=\"%.1f\" r=\"14\" fill=\"%s\" stroke=\"black\" stroke-width=\"%d\"/>\n", px, py,
            c->q > 0 ? "#d62728" : "#1f77b4", destacada ? 4 : 1);
    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"18\" font-weight=\"bold\" fill=\"white\" text-anchor=\"middle\">%s</text>\n",
            px, py + 6, c->q > 0 ? "+" : "&#8722;");
    svg_texto(fp, px, py - 20, 12, "middle", 0, "%s", c->nombre);
}

static void svg_leyenda_cargas(FILE *fp, double x, double y)
{
    fprintf(fp, "<circle cx=\"%.1f\" cy=\"%.1f\" r=\"6\" fill=\"#d62728\" stroke=\"black\"/><text x=\"%.1f\" y=\"%.1f\" font-size=\"12\">Carga positiva (+)</text>\n", x, y, x + 12, y + 4);
    fprintf(fp, "<circle cx=\"%.1f\" cy=\"%.1f\" r=\"6\" fill=\"#1f77b4\" stroke=\"black\"/><text x=\"%.1f\" y=\"%.1f\" font-size=\"12\">Carga negativa (&#8722;)</text>\n", x + 170, y, x + 182, y + 4);
}

static const char *COLF[] = {"#ff7f0e", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#17becf"};

static void extension(const Carga *c, int n, const Punto *p, int np, double *x0, double *x1, double *y0, double *y1, double *span)
{
    double xa = c[0].x, xb = c[0].x, ya = c[0].y, yb = c[0].y;
    for (int i = 0; i < n; i++) { if (c[i].x < xa) xa = c[i].x; if (c[i].x > xb) xb = c[i].x; if (c[i].y < ya) ya = c[i].y; if (c[i].y > yb) yb = c[i].y; }
    for (int i = 0; i < np; i++) { if (p[i].x < xa) xa = p[i].x; if (p[i].x > xb) xb = p[i].x; if (p[i].y < ya) ya = p[i].y; if (p[i].y > yb) yb = p[i].y; }
    double s = fmax(xb - xa, yb - ya);
    if (s < 1e-9) s = 1.0;
    double pad = 0.35 * s;
    *x0 = xa - pad; *x1 = xb + pad; *y0 = ya - pad; *y1 = yb + pad; *span = s;
}

/* ---- Figura de fuerzas ---- */
static void svg_fuerzas(const char *archivo, const Carga *c, int n, int idx, const Fuerza *f, int nf,
                        const Vec *neta, int dim, int iul)
{
    double x0, x1, y0, y1, span, fl = UL_F[iul];
    extension(c, n, NULL, 0, &x0, &x1, &y0, &y1, &span);
    int W = 900, H = dim == 2 ? 720 : 430;
    if (dim == 1) { y0 = -0.45 * span; y1 = 0.45 * span; }
    Vista v; vista_init(&v, x0, x1, y0, y1, W, H);
    char tit[96]; snprintf(tit, sizeof tit, "Fuerzas sobre %s (longitud de flecha proporcional a |F|)", c[idx].nombre);
    FILE *fp = svg_abrir(archivo, W, H, tit);
    if (!fp) return;
    svg_ejes(fp, &v, fl, UL_N[iul], dim);
    if (dim == 1) fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#999\"/>\n", SX(&v, x0), SY(&v, 0), SX(&v, x1), SY(&v, 0));

    double fmax = neta->mag;
    for (int k = 0; k < nf; k++) if (f[k].mag > fmax) fmax = f[k].mag;
    if (fmax <= 0) fmax = 1;
    double largo = 0.30 * span;                  /* la fuerza más grande mide 30 % del sistema */
    double px = c[idx].x, py = c[idx].y;

    for (int k = 0; k < nf; k++) {
        double dy = dim == 1 ? 0.08 * span * (k + 1) : 0.0;       /* en 1D se separan para no encimarse */
        double tx = px + f[k].fx / fmax * largo, ty = py + f[k].fy / fmax * largo + dy;
        svg_flecha(fp, SX(&v, px), SY(&v, py + dy), SX(&v, tx), SY(&v, ty), COLF[k % 6], 3);
        svg_texto(fp, SX(&v, tx), SY(&v, ty) - 8, 11, "middle", 0, "%.4g N", f[k].mag);
    }
    if (!neta->nulo) {
        double dy = dim == 1 ? -0.08 * span : 0.0;
        double tx = px + neta->ex / fmax * largo, ty = py + neta->ey / fmax * largo + dy;
        svg_flecha(fp, SX(&v, px), SY(&v, py + dy), SX(&v, tx), SY(&v, ty), "black", 5);
        svg_texto(fp, SX(&v, tx), SY(&v, ty) + 18, 12, "middle", 1, "F neta = %.4g N", neta->mag);
    }
    for (int i = 0; i < n; i++) svg_carga(fp, &v, &c[i], i == idx);

    /* leyenda */
    double lx = 80, ly = 50;
    svg_leyenda_cargas(fp, lx, ly);
    for (int k = 0; k < nf; k++)
        fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"%s\" stroke-width=\"3\"/>"
                    "<text x=\"%.1f\" y=\"%.1f\" font-size=\"12\">F de %s sobre %s = %.4g N (%s)</text>\n",
                lx + 36, ly + 28 + 18 * k, lx + 48, ly + 28 + 18 * k, COLF[k % 6], lx + 54, ly + 32 + 18 * k,
                c[f[k].origen].nombre, c[idx].nombre, f[k].mag, f[k].repulsiva ? "repulsiva" : "atractiva");
    fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"black\" stroke-width=\"5\"/>"
                "<text x=\"%.1f\" y=\"%.1f\" font-size=\"12\">Fuerza neta = %.4g N</text>\n",
            lx + 36, ly + 28 + 18 * nf, lx + 48, ly + 28 + 18 * nf, lx + 54, ly + 32 + 18 * nf, neta->mag);
    svg_cerrar(fp);
}

/* ---- Mapa de intensidad: rampa de color tipo viridis ---- */
static void color_rampa(double t, int *r, int *g, int *b)
{
    static const int A[5][3] = {{68, 1, 84}, {59, 82, 139}, {33, 145, 140}, {94, 201, 98}, {253, 231, 37}};
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    double s = t * 4; int i = (int)s; if (i > 3) i = 3;
    double u = s - i;
    *r = (int)(A[i][0] + u * (A[i + 1][0] - A[i][0]));
    *g = (int)(A[i][1] + u * (A[i + 1][1] - A[i][1]));
    *b = (int)(A[i][2] + u * (A[i + 1][2] - A[i][2]));
}

static int cmp_dbl(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }

#define NG 70
static void svg_mapa(FILE *fp, const Vista *v, const Carga *c, int n, double span)
{
    static double L[NG * NG], S[NG * NG];
    double dx = (v->xmax - v->xmin) / NG, dy = (v->ymax - v->ymin) / NG;
    for (int j = 0; j < NG; j++)
        for (int i = 0; i < NG; i++) {
            double ex, ey;
            campo_graf(c, n, v->xmin + (i + 0.5) * dx, v->ymax - (j + 0.5) * dy, 0.02 * span, &ex, &ey);
            L[j * NG + i] = log10(hypot(ex, ey) + 1e-300);
        }
    memcpy(S, L, sizeof L);
    qsort(S, NG * NG, sizeof(double), cmp_dbl);
    double lo = S[(int)(0.02 * NG * NG)], hi = S[(int)(0.995 * NG * NG)];
    if (hi - lo < 1e-9) hi = lo + 1;
    for (int j = 0; j < NG; j++)
        for (int i = 0; i < NG; i++) {
            int r, g, b;
            color_rampa((L[j * NG + i] - lo) / (hi - lo), &r, &g, &b);
            fprintf(fp, "<rect x=\"%.2f\" y=\"%.2f\" width=\"%.2f\" height=\"%.2f\" fill=\"rgb(%d,%d,%d)\" shape-rendering=\"crispEdges\"/>\n",
                    SX(v, v->xmin + i * dx), SY(v, v->ymax - j * dy), dx * v->esc + 0.6, dy * v->esc + 0.6, r, g, b);
        }
    /* barra de color */
    double bx = v->W - 45, by = MARGEN, bh = v->H - 2 * MARGEN;
    for (int k = 0; k < 60; k++) {
        int r, g, b; color_rampa(1.0 - k / 59.0, &r, &g, &b);
        fprintf(fp, "<rect x=\"%.1f\" y=\"%.1f\" width=\"16\" height=\"%.2f\" fill=\"rgb(%d,%d,%d)\"/>\n", bx, by + bh * k / 60.0, bh / 60.0 + 0.6, r, g, b);
    }
    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\">10^%.1f</text><text x=\"%.1f\" y=\"%.1f\" font-size=\"11\">10^%.1f</text>\n", bx - 6, by - 6, hi, bx - 6, by + bh + 14, lo);
    fprintf(fp, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" text-anchor=\"middle\" transform=\"rotate(90 %.1f %.1f)\">|E| (N/C), escala logarítmica</text>\n",
            bx + 30, by + bh / 2, bx + 30, by + bh / 2);
}

/* ---- Líneas de campo: se integra dr = +-E/|E| ds desde cada carga ---- */
static void svg_lineas(FILE *fp, const Vista *v, const Carga *c, int n, double span)
{
    double h = 0.008 * span, pared = 0.03 * span;
    for (int ic = 0; ic < n; ic++) {
        double dir = c[ic].q > 0 ? 1.0 : -1.0;       /* se sale de las + y se llega a las - */
        for (int s = 0; s < 14; s++) {
            double ang = 2 * PI * s / 14.0;
            double x = c[ic].x + 0.05 * span * cos(ang), y = c[ic].y + 0.05 * span * sin(ang);
            int pasos = 0, mitad = -1; double mex = 0, mey = 0, mx = 0, my = 0;
            fprintf(fp, "<polyline fill=\"none\" stroke=\"white\" stroke-width=\"1.2\" opacity=\"0.9\" points=\"");
            for (; pasos < 4000; pasos++) {
                double ex, ey; campo_graf(c, n, x, y, 0.0, &ex, &ey);
                double m = hypot(ex, ey); if (m <= 0) break;
                ex /= m; ey /= m;
                if (pasos % 3 == 0) fprintf(fp, "%.1f,%.1f ", SX(v, x), SY(v, y));
                if (pasos == 150) { mitad = pasos; mx = x; my = y; mex = ex; mey = ey; }   /* flecha de sentido */
                x += dir * h * ex; y += dir * h * ey;
                if (x < v->xmin || x > v->xmax || y < v->ymin || y > v->ymax) break;
                int cerca = 0;
                for (int j = 0; j < n; j++) if (j != ic && hypot(x - c[j].x, y - c[j].y) < pared) cerca = 1;
                if (cerca) break;
            }
            fprintf(fp, "\"/>\n");
            if (mitad >= 0) {                        /* punta de flecha que indica el sentido de E */
                double sx = SX(v, mx), sy = SY(v, my), ux = mex, uy = -mey;   /* y de pantalla invertida */
                fprintf(fp, "<polygon fill=\"white\" points=\"%.1f,%.1f %.1f,%.1f %.1f,%.1f\"/>\n",
                        sx + ux * 5, sy + uy * 5, sx - ux * 4 - uy * 3, sy - uy * 4 + ux * 3, sx - ux * 4 + uy * 3, sy - uy * 4 - ux * 3);
            }
        }
    }
}

/* ---- Figura de campo ---- */
static void svg_campo(const char *archivo, const Carga *c, int n, const Punto *p, const Vec *E, int np, int dim, int iul)
{
    double x0, x1, y0, y1, span, fl = UL_F[iul];
    extension(c, n, p, np, &x0, &x1, &y0, &y1, &span);
    int W = dim == 2 ? 960 : 900, H = dim == 2 ? 760 : 430;
    if (dim == 1) { y0 = -0.45 * span; y1 = 0.45 * span; }
    Vista v; vista_init(&v, x0, x1, y0, y1, W, H);
    FILE *fp = svg_abrir(archivo, W, H, dim == 2 ? "Campo eléctrico: mapa de intensidad, líneas de campo y vectores E"
                                                  : "Campo eléctrico en los puntos elegidos (flecha = sentido de E)");
    if (!fp) return;
    if (dim == 2) { svg_mapa(fp, &v, c, n, span); svg_lineas(fp, &v, c, n, span); }
    svg_ejes(fp, &v, fl, UL_N[iul], dim);
    if (dim == 1) fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#999\"/>\n", SX(&v, x0), SY(&v, 0), SX(&v, x1), SY(&v, 0));

    double emax = 0;
    for (int k = 0; k < np; k++) if (E[k].mag > emax) emax = E[k].mag;
    if (emax <= 0) emax = 1;
    for (int k = 0; k < np; k++) {
        double dy = dim == 1 ? 0.12 * span : 0.0;
        double tx = p[k].x + E[k].ex / emax * 0.18 * span, ty = p[k].y + E[k].ey / emax * 0.18 * span + dy;
        double sx = SX(&v, p[k].x), sy = SY(&v, p[k].y);
        fprintf(fp, "<path d=\"M%.1f %.1f L%.1f %.1f M%.1f %.1f L%.1f %.1f\" stroke=\"black\" stroke-width=\"3\"/>\n", sx - 5, sy - 5, sx + 5, sy + 5, sx - 5, sy + 5, sx + 5, sy - 5);
        svg_flecha(fp, sx, SY(&v, p[k].y + dy), SX(&v, tx), SY(&v, ty), "white", 7);       /* contorno */
        svg_flecha(fp, sx, SY(&v, p[k].y + dy), SX(&v, tx), SY(&v, ty), "black", 3.5);
        if (dim == 2)
            svg_texto(fp, sx + 10, sy + 24, 12, "start", 0, "P%d  |E| = %.3g N/C", k + 1, E[k].mag);
        else
            svg_texto(fp, sx, sy + 40, 12, "middle", 0, "P%d  Ex = %+.3g N/C", k + 1, E[k].ex);
    }
    for (int i = 0; i < n; i++) svg_carga(fp, &v, &c[i], 0);
    svg_leyenda_cargas(fp, 80, 50);
    svg_cerrar(fp);
}

/* ============================================================ CASOS DE PRUEBA */
static void cargar_caso(int caso, Carga *c, int *n, Punto *p, int *np, int *dim, int *idx)
{
    *idx = 0;
    if (caso == 1) {            /* 1D: q1=+3uC en 0, q2=-2uC en 0.30 m, q3=+4uC en 0.50 m */
        *dim = 1; *n = 3; *np = 3;
        c[0] = (Carga){"q1", 3e-6, 0.0, 0}; c[1] = (Carga){"q2", -2e-6, 0.30, 0}; c[2] = (Carga){"q3", 4e-6, 0.50, 0};
        p[0] = (Punto){0.15, 0}; p[1] = (Punto){0.40, 0}; p[2] = (Punto){-0.20, 0};
    } else if (caso == 2) {     /* 2D: triángulo 3-4-5, fuerza sobre q1, campo en 3 puntos */
        *dim = 2; *n = 3; *np = 3;
        c[0] = (Carga){"q1", 4e-6, 0.0, 0.0}; c[1] = (Carga){"q2", -3e-6, 0.40, 0.0}; c[2] = (Carga){"q3", 2e-6, 0.0, 0.30};
        p[0] = (Punto){0.20, 0.20}; p[1] = (Punto){0.40, 0.30}; p[2] = (Punto){-0.20, -0.20};
    } else {                    /* caso 3, 2D: dipolo (q1,q2) + q3 y q4; fuerza sobre q3; campo en 4 puntos */
        *dim = 2; *n = 4; *np = 4; *idx = 2;
        c[0] = (Carga){"q1",  5e-6, 0.0, 0.0};  c[1] = (Carga){"q2", -5e-6, 0.60, 0.0};
        c[2] = (Carga){"q3",  2e-6, 0.30, 0.40}; c[3] = (Carga){"q4", -1e-6, 0.30, -0.40};
        p[0] = (Punto){0.30, 0.0};   /* punto medio del dipolo */
        p[1] = (Punto){0.30, 0.20};  /* sobre el eje de simetría */
        p[2] = (Punto){-0.30, 0.20}; /* fuera del dipolo, lado izquierdo */
        p[3] = (Punto){0.90, -0.20}; /* fuera del dipolo, lado derecho */
    }
}

/* ===================================================================== MAIN */
int main(int argc, char **argv)
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    Carga c[MAXQ]; Punto p[MAXP]; Fuerza f[MAXQ]; Vec E[MAXP], neta;
    int n = 0, np = 0, dim = 1, idx = 0, iuq = 2, iul = 0;       /* por defecto uC y m */

    printf("=== Simulador de cargas puntuales: fuerzas y campo eléctrico ===\n");
    printf("(k = %.2e N m^2/C^2)\n", K);

    int modo_caso = 0;
    if (argc == 3 && strcmp(argv[1], "--caso") == 0) modo_caso = atoi(argv[2]);

    if (modo_caso >= 1 && modo_caso <= 3) {
        cargar_caso(modo_caso, c, &n, p, &np, &dim, &idx);
        printf("\n[Ejecutando caso de prueba %d: %s]\n", modo_caso,
               modo_caso == 1 ? "1D, tres cargas alineadas, fuerza sobre q1" :
               modo_caso == 2 ? "2D, triángulo 3-4-5, fuerza sobre q1" :
                                "2D, dipolo + 2 cargas, fuerza sobre q3, campo en 4 puntos");
    } else {
        /* ---------- Entrada de datos ---------- */
        dim = leer_entero("\nDimensión del problema (1 = 1D, 2 = 2D): ", 1, 2);
        iuq = elegir_unidad("\nUnidad de carga:", UQ_N, 5);
        iul = elegir_unidad("\nUnidad de longitud:", UL_N, 3);
        int minq = dim == 1 ? 2 : 3;
        printf("\nSe requieren al menos %d cargas en %dD.\n", minq, dim);
        n = leer_entero("Número de cargas: ", minq, MAXQ);
        for (int i = 0; i < n; i++) {
            for (;;) {
                char def[24], buf[64], pr[96];
                printf("\n--- Carga %d ---\n", i + 1);
                snprintf(def, sizeof def, "q%d", i + 1);
                snprintf(pr, sizeof pr, "Nombre (Enter = %s): ", def);
                leer_linea(pr, buf, sizeof buf);
                limpiar_nombre(buf);
                if (buf[0] == 0) strcpy(buf, def);
                buf[sizeof c[i].nombre - 1] = 0;
                int dup = 0;
                for (int j = 0; j < i; j++) if (strcmp(c[j].nombre, buf) == 0) dup = 1;
                if (dup) { printf("  Ya existe una carga con ese nombre.\n"); continue; }

                snprintf(pr, sizeof pr, "Valor de la carga con signo (%s): ", UQ_N[iuq]);
                double q = leer_double(pr) * UQ_F[iuq];
                if (q == 0) { printf("  La carga no puede ser cero.\n"); continue; }
                snprintf(pr, sizeof pr, "Posición x (%s): ", UL_N[iul]);
                double x = leer_double(pr) * UL_F[iul], y = 0;
                if (dim == 2) { snprintf(pr, sizeof pr, "Posición y (%s): ", UL_N[iul]); y = leer_double(pr) * UL_F[iul]; }
                int otra = en_misma_posicion(c, i, x, y);
                if (otra) { printf("  Esa posición ya la ocupa %s; no se permiten dos cargas en el mismo punto.\n", c[otra - 1].nombre); continue; }
                strcpy(c[i].nombre, buf); c[i].q = q; c[i].x = x; c[i].y = y;
                break;
            }
        }
        printf("\nPuntos donde se calculará el campo (mínimo 3).\n");
        np = leer_entero("Número de puntos: ", 3, MAXP);
        for (int k = 0; k < np; k++) {
            for (;;) {
                char pr[96];
                printf("\n--- Punto P%d ---\n", k + 1);
                snprintf(pr, sizeof pr, "x (%s): ", UL_N[iul]);
                double x = leer_double(pr) * UL_F[iul], y = 0;
                if (dim == 2) { snprintf(pr, sizeof pr, "y (%s): ", UL_N[iul]); y = leer_double(pr) * UL_F[iul]; }
                int sobre = en_misma_posicion(c, n, x, y);
                if (sobre) { printf("  El punto coincide con %s: no se calcula el campo en la posición de una carga.\n", c[sobre - 1].nombre); continue; }
                p[k].x = x; p[k].y = y;
                break;
            }
        }
    }

    /* ---------- Campo (no depende de la carga elegida) ---------- */
    for (int k = 0; k < np; k++) campo_en(c, n, p[k].x, p[k].y, dim, &E[k]);

    /* ---------- Fuerzas sobre la carga elegida ---------- */
    int primera = 1;
    do {
        if (!modo_caso) {
            printf("\nCargas disponibles:\n");
            for (int i = 0; i < n; i++) printf("  %d) %s\n", i + 1, c[i].nombre);
            idx = leer_entero("Elija la carga sobre la que se calcula la fuerza: ", 1, n) - 1;
        }
        int nf = fuerzas_sobre(c, n, idx, f);
        double fmax = 0; for (int k = 0; k < nf; k++) if (f[k].mag > fmax) fmax = f[k].mag;
        double sx = 0, sy = 0; for (int k = 0; k < nf; k++) { sx += f[k].fx; sy += f[k].fy; }
        resultante(sx, sy, fmax, dim, &neta);

        if (primera) imprimir_resultados(c, n, idx, f, nf, &neta, p, E, np, dim, iul, iuq);
        else {
            imprimir_resultados(c, n, idx, f, nf, &neta, p, E, 0, dim, iul, iuq);   /* np=0: sin repetir el campo */
        }
        verificar_FqE(c, n, idx, &neta, dim);

        char arch[64];
        if (modo_caso) snprintf(arch, sizeof arch, "caso%d_fuerzas.svg", modo_caso);
        else           snprintf(arch, sizeof arch, "fuerzas_%d.svg", idx + 1);
        svg_fuerzas(arch, c, n, idx, f, nf, &neta, dim, iul);
        printf("\n  Gráfica de fuerzas guardada en %s\n", arch);
        if (primera) {
            if (modo_caso) snprintf(arch, sizeof arch, "caso%d_campo.svg", modo_caso);
            else           snprintf(arch, sizeof arch, "campo.svg");
            svg_campo(arch, c, n, p, E, np, dim, iul);
            printf("  Gráfica de campo guardada en %s\n", arch);
        }
        primera = 0;
        if (modo_caso) break;
    } while (si_no("\n¿Calcular la fuerza sobre otra carga? (s/n): "));

    printf("\nAbra los archivos .svg en un navegador para ver las gráficas.\n");
    return 0;
}
