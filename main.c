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

int main(void)
{
    // Test for task 1.1 and 1.2:
    uint32_t p = 17;
    int n = 2, N = 4;
    ff_elem w[2] = {3, 5};       /* W(x) = 3 + 5x */
    ff_elem a[4] = {1, 2, 3, 4}; /* Evaluation points */
    ff_elem c[4], w_rec[2];

    rs_encode(w, n, a, N, p, c);

    // printf("Codeword: ");
    // for (int i = 0; i < N; i++)
    // {
    //     printf("%u ", c[i]);
    // }
    // printf("\n");
    // rs_encode(w, n, a, N, p, c);
    rs_encode(w, n, a, N, p, c);
    rs_decode_no_errors(c, n, a, p, w_rec);

    printf("Original:  %u %u\n", w[0], w[1]);
    printf("Recovered: %u %u\n", w_rec[0], w_rec[1]);
    return 0;
}