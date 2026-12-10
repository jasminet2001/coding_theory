#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include "finite_field_arithmetic.h"

/* Evaluates W(x) = w[0] + w[1]*x + ... + w[n-1]*x^(n-1) mod p */
ff_elem eval_poly(const ff_elem *w, int n, ff_elem x, uint32_t p)
{
    ff_elem res = 0;
    for (int j = n - 1; j >= 0; j--)
    {
        res = ff_add(ff_mul(res, x, p), w[j], p);
    }
    return res;
}

/* Task 1.1: Computes codeword c[i] = W(a[i]) for i = 0..N-1 points*/
void rs_encode(const ff_elem *w, int n, const ff_elem *a, int N, uint32_t p, ff_elem *c)
{
    for (int i = 0; i < N; i++)
    {
        c[i] = eval_poly(w, n, a[i], p);
    }
}

/* Task 1.2: */
/* Solves A * x = b over F_p using Gauss-Jordan elimination.
 * A is a flat (rows x cols) matrix, b has length rows, x has length cols.
 * Modifies A and b in-place. Free variables (if any) are set to 0. */
void solve_linear_system(ff_elem *A, ff_elem *b, int rows, int cols, uint32_t p, ff_elem *x)
{
    int *pivot_col = malloc((size_t)rows * sizeof(int));
    int pivot_r = 0;

    for (int col = 0; col < cols && pivot_r < rows; col++)
    {
        /* 1. Find a non-zero pivot in this column */
        int found = -1;
        for (int r = pivot_r; r < rows; r++)
        {
            if (A[r * cols + col] != 0)
            {
                found = r;
                break;
            }
        }
        if (found == -1)
            continue; /* skip column */

        /* 2. Swap pivot row into place */
        if (found != pivot_r)
        {
            for (int c = col; c < cols; c++)
            {
                ff_elem tmp = A[pivot_r * cols + c];
                A[pivot_r * cols + c] = A[found * cols + c];
                A[found * cols + c] = tmp;
            }
            ff_elem tmp = b[pivot_r];
            b[pivot_r] = b[found];
            b[found] = tmp;
        }

        /* 3. Scale pivot row so the pivot becomes 1 */
        ff_elem inv_piv = ff_inv(A[pivot_r * cols + col], p);
        for (int c = col; c < cols; c++)
        {
            A[pivot_r * cols + c] = ff_mul(A[pivot_r * cols + c], inv_piv, p);
        }
        b[pivot_r] = ff_mul(b[pivot_r], inv_piv, p);

        /* 4. Eliminate this column from all other rows */
        for (int r = 0; r < rows; r++)
        {
            if (r == pivot_r)
                continue;
            ff_elem factor = A[r * cols + col];
            if (factor == 0)
                continue;
            for (int c = col; c < cols; c++)
            {
                ff_elem sub = ff_mul(factor, A[pivot_r * cols + c], p);
                A[r * cols + c] = ff_add(A[r * cols + c], ff_neg(sub, p), p);
            }
            ff_elem sub_b = ff_mul(factor, b[pivot_r], p);
            b[r] = ff_add(b[r], ff_neg(sub_b, p), p);
        }

        pivot_col[pivot_r] = col;
        pivot_r++;
    }

    /* Extract solution (free variables remain 0) */
    for (int c = 0; c < cols; c++)
        x[c] = 0;
    for (int r = 0; r < pivot_r; r++)
    {
        x[pivot_col[r]] = b[r];
    }

    free(pivot_col);
}

/* Task 1.2: Recovers w of length n from the first n entries of c(w) */
void rs_decode_no_errors(const ff_elem *c, int n, const ff_elem *a, uint32_t p, ff_elem *w)
{
    ff_elem *A = malloc((size_t)n * n * sizeof(ff_elem));
    ff_elem *b = malloc((size_t)n * sizeof(ff_elem));

    /* Build the n x n Vandermonde matrix: A[i][j] = a[i]^j */
    for (int i = 0; i < n; i++)
    {
        ff_elem pow_a = 1;
        for (int j = 0; j < n; j++)
        {
            A[i * n + j] = pow_a;
            pow_a = ff_mul(pow_a, a[i], p);
        }
        b[i] = c[i];
    }

    solve_linear_system(A, b, n, n, p, w);

    free(A);
    free(b);
}

// Task 3.3:
/* Computes W = G / E over F_p.
 * G has length lenG (degree <= lenG - 1), E has length lenE (degree = lenE - 1).
 * W must have space for (lenG - lenE + 1) elements. */
void poly_div(const ff_elem *G, int lenG, const ff_elem *E, int lenE, uint32_t p, ff_elem *W)
{
    int degE = lenE - 1;
    ff_elem *rem = malloc((size_t)lenG * sizeof(ff_elem));
    for (int i = 0; i < lenG; i++)
        rem[i] = G[i];

    for (int i = lenG - 1; i >= degE; i--)
    {
        ff_elem q = ff_div(rem[i], E[degE], p);
        W[i - degE] = q;
        if (q != 0)
        {
            for (int j = 0; j <= degE; j++)
            {
                ff_elem sub = ff_mul(q, E[j], p);
                rem[i - degE + j] = ff_add(rem[i - degE + j], ff_neg(sub, p), p);
            }
        }
    }
    free(rem);
}

/* Task 3.3: Welch-Berlekamp decoder for up to e = (N - n) / 2 errors */
void rs_decode_wb(const ff_elem *y, int N, const ff_elem *a, int n, uint32_t p, ff_elem *w)
{
    int e = (N - n) / 2;
    int lenG = n + e;
    int cols = lenG + e; /* n + 2e unknowns: g_0..g_{n+e-1}, e_0..e_{e-1} */

    ff_elem *M = malloc((size_t)N * cols * sizeof(ff_elem));
    ff_elem *b = malloc((size_t)N * sizeof(ff_elem));
    ff_elem *sol = malloc((size_t)cols * sizeof(ff_elem));

    /* Build M and b from G(a_i) - y_i * E(a_i) = 0 (with E monic of degree e) */
    for (int i = 0; i < N; i++)
    {
        ff_elem pow_a = 1;
        /* Columns for G: a_i^0, a_i^1, ..., a_i^{n+e-1} */
        for (int j = 0; j < lenG; j++)
        {
            M[i * cols + j] = pow_a;
            pow_a = ff_mul(pow_a, a[i], p);
        }

        /* Columns for E: -y_i * a_i^0, ..., -y_i * a_i^{e-1} */
        ff_elem neg_y = ff_neg(y[i], p);
        pow_a = 1;
        for (int k = 0; k < e; k++)
        {
            M[i * cols + lenG + k] = ff_mul(neg_y, pow_a, p);
            pow_a = ff_mul(pow_a, a[i], p);
        }

        /* Right-hand side: y_i * a_i^e */
        b[i] = ff_mul(y[i], pow_a, p);
    }

    solve_linear_system(M, b, N, cols, p, sol);

    /* Extract G (length n+e) and monic E (length e+1) */
    ff_elem *G = sol;
    ff_elem *E = malloc((size_t)(e + 1) * sizeof(ff_elem));
    for (int k = 0; k < e; k++)
        E[k] = sol[lenG + k];
    E[e] = 1;

    poly_div(G, lenG, E, e + 1, p, w);

    free(E);
    free(sol);
    free(b);
    free(M);
}

// Task 4.2:

int main(void)
{
    // Test for task 1.1 and 1.2:
    // uint32_t p = 17;
    // int n = 2, N = 4;
    // ff_elem w[2] = {3, 5};       /* W(x) = 3 + 5x */
    // ff_elem a[4] = {1, 2, 3, 4}; /* Evaluation points */
    // ff_elem c[4], w_rec[2];

    // rs_encode(w, n, a, N, p, c);

    // printf("Codeword: ");
    // for (int i = 0; i < N; i++)
    // {
    //     printf("%u ", c[i]);
    // }
    // printf("\n");
    // rs_encode(w, n, a, N, p, c);
    // rs_encode(w, n, a, N, p, c);
    // rs_decode_no_errors(c, n, a, p, w_rec);

    // printf("Original:  %u %u\n", w[0], w[1]);
    // printf("Recovered: %u %u\n", w_rec[0], w_rec[1]);

    // Test for task 3.3:
    uint32_t p = 17;
    int N = 16, n = 8;
    ff_elem alpha = 3;

    ff_elem a[16], c[16], y[16], w_rec[8];
    ff_elem w[8] = {1, 2, 3, 4, 5, 6, 7, 8};

    /* Setting a[i] = alpha^i mod p */
    a[0] = 1;
    for (int i = 1; i < N; i++)
        a[i] = ff_mul(a[i - 1], alpha, p);

    /* Encode */
    rs_encode(w, n, a, N, p, c);
    for (int i = 0; i < N; i++)
        y[i] = c[i];

    /* 4 errors (the maximum possible for N=16, n=8) */
    y[2] = ff_add(y[2], 5, p);
    y[5] = ff_add(y[5], 11, p);
    y[10] = ff_add(y[10], 3, p);
    y[15] = ff_add(y[15], 9, p);

    /* Decode */
    rs_decode_wb(y, N, a, n, p, w_rec);

    /* Print clean codeword vs. corrupted received vector */
    printf("Clean c:   ");
    for (int i = 0; i < N; i++)
        printf("%2u ", c[i]);
    printf("\nCorrupt y: ");
    for (int i = 0; i < N; i++)
    {
        if (y[i] != c[i])
            printf("%2u*", y[i]); /* Mark corrupted positions */
        else
            printf("%2u ", y[i]);
    }
    printf("\n\n");

    /* Print original vs. recovered message */
    printf("Original:  ");
    for (int i = 0; i < n; i++)
        printf("%u ", w[i]);
    printf("\nRecovered: ");
    for (int i = 0; i < n; i++)
        printf("%u ", w_rec[i]);
    printf("\n");

    return 0;
}