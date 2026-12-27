#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "slab.h"
/* stdin: nslab G, then G lines "level count"; prints the bound */
int main(void) { int ns; long G; while (scanf("%d %ld", &ns, &G) == 2) {
    double *e = calloc(G+1, 8), *nb = calloc(G+1, 8), *a = calloc(G+1, 8), *b = calloc(G+1, 8);
    for (long g = 1; g <= G; g++) { double c; if (scanf("%lf %lf", e+g, &c) != 2) return 1; nb[g] = nb[g-1]+c; a[g] = a[g-1]+e[g]*c; b[g] = b[g-1]+e[g]*(e[g]-e[g-1]); }
    printf("%.17g\n", lam_slab(e, nb, a, b, G, ns)); free(e); free(nb); free(a); free(b); } return 0; }
