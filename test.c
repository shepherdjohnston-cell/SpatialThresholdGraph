#include "a4_api.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

static int failures = 0;

#define CHECK(cond, ...) do { if (!(cond)) { failures++; \
    printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

/* ---------- brute-force references ---------- */

static size_t brute_query(const Point *p, size_t n, Point c, double r,
                          size_t min_index, size_t *out) {
    size_t cnt = 0;
    for (size_t j = min_index; j < n; j++)
        if (fabs(p[j].x - c.x) <= r && fabs(p[j].y - c.y) <= r &&
            fabs(p[j].z - c.z) <= r)
            out[cnt++] = j;
    return cnt;
}

static size_t bfind(size_t *par, size_t x) {
    while (par[x] != x) x = par[x] = par[par[x]];
    return x;
}

static GraphStats brute_graph(const Point *p, size_t n, double r) {
    GraphStats g = {0, 1};
    if (n == 0) return g;
    size_t *par = malloc(n * sizeof *par);
    for (size_t i = 0; i < n; i++) par[i] = i;
    size_t comps = n;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++) {
            double dx = p[j].x - p[i].x, dy = p[j].y - p[i].y, dz = p[j].z - p[i].z;
            if (dx * dx + dy * dy + dz * dz <= r * r) {
                g.edges++;
                size_t a = bfind(par, i), b = bfind(par, j);
                if (a != b) { par[a] = b; comps--; }
            }
        }
    g.connected = (comps == 1);
    free(par);
    return g;
}

/* ---------- point generators ---------- */

static double rnd(double scale) { return rand() / (double)RAND_MAX * scale; }

static const char *kind_name[] = {"random", "grid", "identical", "plane z=0",
                                  "sorted line", "half duplicates"};
#define NKINDS 6

static Point *gen(size_t n, int kind) {
    Point *p = malloc((n ? n : 1) * sizeof *p);
    for (size_t i = 0; i < n; i++) {
        switch (kind) {
        case 0: p[i] = (Point){rnd(10), rnd(10), rnd(10)}; break;
        case 1: p[i] = (Point){rand() % 4, rand() % 4, rand() % 4}; break;
        case 2: p[i] = (Point){3, 3, 3}; break;
        case 3: p[i] = (Point){rand() % 6, rand() % 6, 0}; break;
        case 4: p[i] = (Point){(double)i, 0, 0}; break;
        default:
            if (i % 2) p[i] = (Point){5, 5, 5};
            else p[i] = (Point){rnd(10), rnd(10), rnd(10)};
        }
    }
    return p;
}

static int cmp(const void *a, const void *b) {
    size_t x = *(const size_t *)a, y = *(const size_t *)b;
    return (x > y) - (x < y);
}

/* ---------- query tests ---------- */

static void test_queries(size_t n, int kind, int nq) {
    Point *p = gen(n, kind);
    size_t *a = malloc(n * sizeof *a), *b = malloc(n * sizeof *b);
    KDTree *t = kd_build(p, n);
    CHECK(t != NULL, "build returned NULL n=%zu kind=%s", n, kind_name[kind]);

    double radii[] = {0, 0.5, 1, 2, 5, 20};
    for (int q = 0; q < nq; q++) {
        Point c;
        if (q % 2) c = p[rand() % n];
        else c = (Point){rnd(12) - 1, rnd(12) - 1, rnd(12) - 1};
        double r = radii[rand() % 6];
        size_t mi;
        switch (q % 5) {
        case 0: mi = 0; break;
        case 1: mi = n - 1; break;
        case 2: mi = n; break;
        case 3: mi = n + 5; break;
        default: mi = rand() % (n + 2);
        }
        size_t ca = kd_cube_query(t, c, r, mi, a);
        size_t cb = brute_query(p, n, c, r, mi, b);
        qsort(a, ca, sizeof *a, cmp);
        int ok = (ca == cb);
        for (size_t i = 0; ok && i < ca; i++) ok = (a[i] == b[i]);
        CHECK(ok, "query mismatch n=%zu kind=%s q=%d r=%g min=%zu (got %zu, want %zu)",
              n, kind_name[kind], q, r, mi, ca, cb);
    }
    kd_free(t);
    free(p); free(a); free(b);
}

/* ---------- graph tests ---------- */

static void test_graph(size_t n, int kind) {
    Point *p = gen(n, kind);
    double radii[] = {0, 0.5, 1, 1.5, 3, 20};
    for (int k = 0; k < 6; k++) {
        double r = radii[k];
        GraphStats want = brute_graph(p, n, r);
        GraphStats g1 = graph_stats(p, n, r);
        GraphStats g2 = graph_stats(p, n, r);   /* repeated call */
        CHECK(g1.edges == want.edges && g1.connected == want.connected,
              "graph mismatch n=%zu kind=%s r=%g got (%zu,%d) want (%zu,%d)",
              n, kind_name[kind], r, g1.edges, g1.connected, want.edges, want.connected);
        CHECK(g1.edges == g2.edges && g1.connected == g2.connected,
              "graph repeat differs n=%zu kind=%s r=%g", n, kind_name[kind], r);
    }
    free(p);
}

/* ---------- main ---------- */

int main(void) {
    srand(12345);

    /* NULL / empty handling */
    CHECK(kd_build(NULL, 0) == NULL, "kd_build n=0 should be NULL");
    size_t dummy[1];
    CHECK(kd_cube_query(NULL, (Point){0, 0, 0}, 1.0, 0, dummy) == 0,
          "query on NULL tree should be 0");
    kd_free(NULL);

    /* single point: boundary and min_index */
    {
        Point one[1] = {{1, 2, 3}};
        KDTree *t = kd_build(one, 1);
        size_t out[1];
        CHECK(kd_cube_query(t, (Point){1, 2, 3}, 0, 0, out) == 1 && out[0] == 0,
              "r=0 exact hit should be found");
        CHECK(kd_cube_query(t, (Point){1, 2, 3}, 0, 1, out) == 0,
              "min_index >= n should give 0");
        CHECK(kd_cube_query(t, (Point){2, 2, 3}, 1, 0, out) == 1,
              "point exactly on cube face should be included");
        CHECK(kd_cube_query(t, (Point){2.0001, 2, 3}, 1, 0, out) == 0,
              "point just outside cube should be excluded");
        kd_free(t);
    }

    /* query vs brute force across sizes and point distributions */
    size_t sizes[] = {1, 2, 3, 4, 7, 10, 100, 1000};
    for (size_t s = 0; s < sizeof sizes / sizeof *sizes; s++)
        for (int k = 0; k < NKINDS; k++)
            test_queries(sizes[s], k, 300);

    /* graph_stats vs brute force */
    size_t gsizes[] = {1, 2, 3, 5, 50, 300};
    for (size_t s = 0; s < sizeof gsizes / sizeof *gsizes; s++)
        for (int k = 0; k < NKINDS; k++)
            test_graph(gsizes[s], k);

    /* hand-checked graph cases: x = 0,1,2,10 */
    {
        Point line[4] = {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {10, 0, 0}};
        GraphStats g;
        g = graph_stats(line, 4, 1.0);
        CHECK(g.edges == 2 && g.connected == 0, "line r=1: got (%zu,%d)", g.edges, g.connected);
        g = graph_stats(line, 4, 8.0);
        CHECK(g.edges == 4 && g.connected == 1, "line r=8: got (%zu,%d)", g.edges, g.connected);
        g = graph_stats(line, 4, 10.0);
        CHECK(g.edges == 6 && g.connected == 1, "line r=10: got (%zu,%d)", g.edges, g.connected);
        g = graph_stats(line, 1, 1.0);
        CHECK(g.edges == 0 && g.connected == 1, "n=1: got (%zu,%d)", g.edges, g.connected);
    }

    /* corner case: cube corner is inside the cube but outside the sphere */
    {
        Point two[2] = {{0, 0, 0}, {1, 1, 1}};   /* distance sqrt(3) > 1 */
        GraphStats g = graph_stats(two, 2, 1.0);
        CHECK(g.edges == 0 && g.connected == 0, "cube corner must not count as edge");
    }

    /* performance: degenerate inputs must build quickly */
    {
        size_t n = 200000;
        for (int kind = 2; kind <= 4; kind += 2) {   /* identical, sorted line */
            Point *p = gen(n, kind);
            size_t *out = malloc(n * sizeof *out);
            clock_t t0 = clock();
            KDTree *t = kd_build(p, n);
            size_t cnt = kd_cube_query(t, p[0], 0.0, 0, out);
            double secs = (double)(clock() - t0) / CLOCKS_PER_SEC;
            printf("build+query n=%zu %s: %.3fs (found %zu)\n", n, kind_name[kind], secs, cnt);
            CHECK(secs < 2.0, "too slow on %s", kind_name[kind]);
            if (kind == 2) CHECK(cnt == n, "identical r=0 should find all points");
            kd_free(t);
            free(p); free(out);
        }
    }

    if (failures == 0) printf("ALL TESTS PASSED\n");
    else printf("%d FAILURE(S)\n", failures);
    return failures != 0;
}