/* wordsearch.c — search for cycles of the OEIS A351871 recurrence by their gcd word.
   Author: Juan Oliver (code written with AI assistance).

   Step: (x, y) -> (y, g + (x+y)/g) with g = gcd(x, y).
   On the homogeneous vector (x, y, 1), a step with a prescribed g is the integer
   matrix H_g = [[0,g,0],[1,1,g^2],[0,0,g]] divided by g. A periodic gcd word
   w = (g_1 .. g_P) therefore gives an affine map v -> M v / D (D = g_1 ... g_P),
   and a cycle with that word is a fixed point of it: a solution of
       (p-D) x + q y = -u,   r x + (s-D) y = -w          (M = [[p,q,u],[r,s,w],[0,0,D]]).
   When the determinant is non-zero there is at most one candidate; it is kept only if
   it is a pair of positive integers (odd, in odd mode) AND running the real recurrence
   from it reproduces every gcd of the word and returns to the start. Every reported
   cycle is thus checked against the recurrence itself.

   Words are enumerated as J blocks "1^k G" (k unit steps, then one step with gcd G>1),
   one representative per cyclic rotation of the blocks. A cycle with J non-unit gcds per
   period, run lengths k_i <= K and non-unit gcds G_i <= Gmax has such a word, so
   a clean run proves: no cycle (odd, in odd mode) in that class, whatever the size of its terms.

   usage:
     ./wordsearch odd J K Gmax          enumerate odd words (G odd >= 3)
     ./wordsearch any J K Gmax          enumerate all words (G >= 2), for validation
     ./wordsearch word g1,g2,...        solve one given word and print its cycle
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>

typedef struct { mpz_t a, b, c, d, e, f, D; } Aff;   /* [[a,b,c],[d,e,f],[0,0,D]] */

static void aff_init(Aff *m) { mpz_inits(m->a, m->b, m->c, m->d, m->e, m->f, m->D, NULL); }
static void aff_clear(Aff *m) { mpz_clears(m->a, m->b, m->c, m->d, m->e, m->f, m->D, NULL); }
static void aff_id(Aff *m) {
    mpz_set_ui(m->a, 1); mpz_set_ui(m->b, 0); mpz_set_ui(m->c, 0);
    mpz_set_ui(m->d, 0); mpz_set_ui(m->e, 1); mpz_set_ui(m->f, 0); mpz_set_ui(m->D, 1);
}
static void aff_H(Aff *m, unsigned long g) {
    mpz_set_ui(m->a, 0); mpz_set_ui(m->b, g); mpz_set_ui(m->c, 0);
    mpz_set_ui(m->d, 1); mpz_set_ui(m->e, 1); mpz_set_ui(m->f, g * g); mpz_set_ui(m->D, g);
}
static mpz_t T1, T2;
/* r = n * m   (apply m first, then n); r must not alias n or m */
static void aff_mul(Aff *r, const Aff *n, const Aff *m) {
    mpz_mul(r->a, n->a, m->a); mpz_addmul(r->a, n->b, m->d);
    mpz_mul(r->b, n->a, m->b); mpz_addmul(r->b, n->b, m->e);
    mpz_mul(r->c, n->a, m->c); mpz_addmul(r->c, n->b, m->f); mpz_addmul(r->c, n->c, m->D);
    mpz_mul(r->d, n->d, m->a); mpz_addmul(r->d, n->e, m->d);
    mpz_mul(r->e, n->d, m->b); mpz_addmul(r->e, n->e, m->e);
    mpz_mul(r->f, n->d, m->c); mpz_addmul(r->f, n->e, m->f); mpz_addmul(r->f, n->f, m->D);
    mpz_mul(r->D, n->D, m->D);
}

/* r = H_g * m, cheaply: H_g = [[0,g,0],[1,1,g^2],[0,0,g]]; r must not alias m */
static void aff_applyH(Aff *r, unsigned long g, const Aff *m) {
    mpz_mul_ui(r->a, m->d, g); mpz_mul_ui(r->b, m->e, g); mpz_mul_ui(r->c, m->f, g);
    mpz_add(r->d, m->a, m->d); mpz_add(r->e, m->b, m->e);
    mpz_add(r->f, m->c, m->f); mpz_addmul_ui(r->f, m->D, g * g);
    mpz_mul_ui(r->D, m->D, g);
}

static mpz_t P, Q, Rr, S, det, xn, yn, X, Y, gx, tx, ty, t;
static unsigned long long n_words, n_det0, n_det0_line, n_integral, n_cycles;
static int odd_mode;

/* letters of the word (for verification and printing) */
static unsigned long *letters; static int nlet;

static int verify(void) {   /* run the recurrence from (X,Y) along the word */
    mpz_set(tx, X); mpz_set(ty, Y);
    for (int i = 0; i < nlet; i++) {
        mpz_gcd(gx, tx, ty);
        if (mpz_cmp_ui(gx, letters[i]) != 0) return 0;
        mpz_add(t, tx, ty); mpz_divexact(t, t, gx); mpz_add(t, t, gx);
        mpz_swap(tx, ty); mpz_swap(ty, t);
    }
    return mpz_cmp(tx, X) == 0 && mpz_cmp(ty, Y) == 0;
}

static void print_word(FILE *f) {
    for (int i = 0; i < nlet; i++) fprintf(f, "%s%lu", i ? "," : "", letters[i]);
}

/* try the fixed point of M; letters[] must hold the word */
static void try_word(const Aff *M) {
    n_words++;
    mpz_sub(P, M->a, M->D); mpz_set(Q, M->b); mpz_set(Rr, M->d); mpz_sub(S, M->e, M->D);
    mpz_mul(det, P, S); mpz_submul(det, Q, Rr);
    if (mpz_sgn(det) == 0) {
        /* singular system: consistent iff (-c,-f) lies in the column space */
        n_det0++;
        int consistent;
        if (mpz_sgn(P) || mpz_sgn(Rr)) { mpz_mul(t, Rr, M->c); mpz_submul(t, P, M->f); consistent = mpz_sgn(t) == 0; }
        else if (mpz_sgn(Q) || mpz_sgn(S)) { mpz_mul(t, S, M->c); mpz_submul(t, Q, M->f); consistent = mpz_sgn(t) == 0; }
        else consistent = (mpz_sgn(M->c) == 0 && mpz_sgn(M->f) == 0);
        if (consistent) { n_det0_line++; printf("LINE word="); print_word(stdout); printf("\n"); fflush(stdout); }
        return;
    }
    /* x = (-c*S + Q*f)/det ,  y = (-P*f + c*R)/det */
    mpz_mul(xn, Q, M->f); mpz_submul(xn, M->c, S);
    mpz_mul(yn, M->c, Rr); mpz_submul(yn, P, M->f);
    if (!mpz_divisible_p(xn, det) || !mpz_divisible_p(yn, det)) return;
    mpz_divexact(X, xn, det); mpz_divexact(Y, yn, det);
    n_integral++;
    if (mpz_sgn(X) <= 0 || mpz_sgn(Y) <= 0) return;
    if (odd_mode && (mpz_even_p(X) || mpz_even_p(Y))) return;
    if (!verify()) return;
    n_cycles++;
    printf("CYCLE period=%d word=", nlet); print_word(stdout);
    printf(" x="); mpz_out_str(stdout, 10, X); printf(" y="); mpz_out_str(stdout, 10, Y);
    printf("\n"); fflush(stdout);
}

/* blocks */
static int J, K; static unsigned long Gmax; static long part = 0, nparts = 1, done0 = 0, total0 = 0, resume0 = 0;
static int bk[8]; static unsigned long bg[8];
static int canonical(void) {   /* block sequence is the lexicographically least rotation */
    for (int s = 1; s < J; s++) {
        for (int i = 0; i < J; i++) {
            int a = (i + s) % J;
            if (bk[a] != bk[i]) { if (bk[a] < bk[i]) return 0; goto next; }
            if (bg[a] != bg[i]) { if (bg[a] < bg[i]) return 0; goto next; }
        }
        next:;
    }
    return 1;
}
static void build_letters(void) {
    nlet = 0;
    for (int i = 0; i < J; i++) {
        for (int k = 0; k < bk[i]; k++) letters[nlet++] = 1;
        letters[nlet++] = bg[i];
    }
}

static Aff *run;                 /* run[k] = H_1^k   (memory O(K), not O(K*NG)) */
static Aff *pre;                 /* pre[j] = run[k] * acc[j], reused across G */
static int NG; static unsigned long *Gs;
static Aff *acc;                 /* acc[j] = product of first j blocks */

static void rec(int j) {
    if (j == J) {
        if (!canonical()) return;
        build_letters();
        try_word(&acc[J]);
        return;
    }
    for (int k = 0; k <= K; k++) {
        if (j > 0 && k < bk[0]) continue;
        aff_mul(&pre[j], &run[k], &acc[j]);
        for (int gi = 0; gi < NG; gi++) {
            bk[j] = k; bg[j] = Gs[gi];
            /* prune: block 0 must be the least block of the rotation */
            if (j > 0 && (bk[j] < bk[0] || (bk[j] == bk[0] && bg[j] < bg[0]))) continue;
            if (j == 0 && ((long)k * NG + gi) % nparts != part) continue;
            if (j == 0 && ++done0 < resume0) continue;   /* already done in an earlier run */
            if (j == 0 && done0 % 50 == 0) {
                printf("PROGRESS first_block k=%d G=%lu (%ld of %ld) words=%llu cycles=%llu\n", k, Gs[gi], done0, total0, n_words, n_cycles);
                fflush(stdout);
            }
            aff_applyH(&acc[j + 1], Gs[gi], &pre[j]);
            rec(j + 1);
        }
    }
}

int main(int argc, char **argv) {
    mpz_inits(T1, T2, P, Q, Rr, S, det, xn, yn, X, Y, gx, tx, ty, t, NULL);
    if (argc == 3 && !strcmp(argv[1], "word")) {
        letters = malloc(sizeof(unsigned long) * 100000); nlet = 0;
        for (char *p = strtok(argv[2], ","); p; p = strtok(NULL, ",")) letters[nlet++] = strtoul(p, 0, 10);
        Aff M, H, tmp; aff_init(&M); aff_init(&H); aff_init(&tmp); aff_id(&M);
        for (int i = 0; i < nlet; i++) {
            aff_H(&H, letters[i]); aff_mul(&tmp, &H, &M);
            Aff sw = M; M = tmp; tmp = sw;
        }
        odd_mode = 0;
        try_word(&M);
        if (!n_cycles) printf("no cycle with this word (det=0: %llu, integral: %llu)\n", n_det0, n_integral);
        return 0;
    }
    if (argc != 5 && argc != 7 && argc != 8) { fprintf(stderr, "usage: %s odd|any J K Gmax [part nparts [resume_from]] | word g1,g2,...\n", argv[0]); return 1; }
    if (argc == 8) resume0 = atol(argv[7]);
    if (argc >= 7) { part = atol(argv[5]); nparts = atol(argv[6]); if (nparts < 1 || part < 0 || part >= nparts) { fprintf(stderr, "bad part\n"); return 1; } }
    odd_mode = !strcmp(argv[1], "odd");
    J = atoi(argv[2]); K = atoi(argv[3]); Gmax = strtoul(argv[4], 0, 10);
    if (J < 1 || J > 8 || K < 0 || Gmax < 2) { fprintf(stderr, "bad arguments\n"); return 1; }
    NG = 0; Gs = malloc(sizeof(unsigned long) * Gmax);
    for (unsigned long g = odd_mode ? 3 : 2; g <= Gmax; g += odd_mode ? 2 : 1) Gs[NG++] = g;
    letters = malloc(sizeof(unsigned long) * (J * (K + 1) + 1));
    Aff H1; aff_init(&H1); aff_H(&H1, 1);
    run = malloc(sizeof(Aff) * (size_t)(K + 1));
    aff_init(&run[0]); aff_id(&run[0]);
    for (int k = 1; k <= K; k++) { aff_init(&run[k]); aff_mul(&run[k], &H1, &run[k - 1]); }
    pre = malloc(sizeof(Aff) * J);
    for (int j = 0; j < J; j++) aff_init(&pre[j]);
    for (long i = 0; i < (long)(K + 1) * NG; i++) if (i % nparts == part) total0++;
    acc = malloc(sizeof(Aff) * (J + 1));
    for (int j = 0; j <= J; j++) aff_init(&acc[j]);
    aff_id(&acc[0]);
    printf("START mode=%s J=%d K=%d Gmax=%lu part=%ld/%ld\n", argv[1], J, K, Gmax, part, nparts);
    if (resume0) printf("RESUME from first-block entry %ld (entries before it were done in an earlier run; add that run's words= at this entry)\n", resume0);
    fflush(stdout);
    rec(0);
    printf("words=%llu det_zero=%llu (consistent lines=%llu) integral=%llu cycles=%llu\n", n_words, n_det0, n_det0_line, n_integral, n_cycles);
    if (n_cycles == 0 && n_det0_line == 0)
        printf("RESULT: no %scycle with %d non-unit gcd(s) per period, unit runs <= %d, gcds <= %lu (part %ld of %ld%s)\n",
               odd_mode ? "odd " : "", J, K, Gmax, part, nparts, resume0 ? ", resumed" : "");
    else if (n_det0_line) printf("NOTE: %llu singular words with a line of fixed points need separate treatment\n", n_det0_line);
    return 0;
}
