/* MaxCut evaluator: reads graphs (n m, then m edges) from stdin,
   prints MaxCut of each.  Gray-code enumeration of bipartitions with
   vertex 0 fixed in side 0; incremental cut update by popcount. */
#include <stdio.h>
#include <stdint.h>
int main(void) {
    int n, m;
    while (scanf("%d %d", &n, &m) == 2) {
        uint32_t adj[32] = {0};
        for (int k = 0; k < m; k++) {
            int i, j;
            if (scanf("%d %d", &i, &j) != 2) return 1;
            adj[i] |= 1u << j;
            adj[j] |= 1u << i;
        }
        uint32_t side = 0;
        int cut = 0, best = 0;
        int total = 1 << (n - 1);
        for (int t = 1; t < total; t++) {
            int v = __builtin_ctz((unsigned)t) + 1;
            int inc = __builtin_popcount(adj[v] & side);
            int deg = __builtin_popcount(adj[v]);
            if ((side >> v) & 1u) { cut += 2*inc - deg; side &= ~(1u << v); }
            else                  { cut += deg - 2*inc; side |=  (1u << v); }
            if (cut > best) best = cut;
        }
        printf("%d\n", best);
        fflush(stdout);
    }
    return 0;
}
