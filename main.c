#include <stdio.h>
#include <stdint.h>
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

int main(void)
{
    uint32_t p = 17;
    int n = 2, N = 4;
    ff_elem w[2] = {3, 5};       /* W(x) = 3 + 5x */
    ff_elem a[4] = {1, 2, 3, 4}; /* Evaluation points */
    ff_elem c[4];

    rs_encode(w, n, a, N, p, c);

    printf("Codeword: ");
    for (int i = 0; i < N; i++)
    {
        printf("%u ", c[i]);
    }
    printf("\n");
    return 0;
}