#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "compute.h"

double sign(x, y)
double x,y;
{
if(y>=0.0) return(fabs(x));
return(-fabs(x));
}

int imin(x, y)
int x,y;
{
if(x<y)return(x);
return(y);
}


void baker_system(double p, double a, Parameters params, double f[2]) {
    f[0] = -params.gamma * p + (params.alpha1 + params.alpha2 * pow(p, 2) /(1.0 + pow(p, 2))) / (1.0 + pow(a, 2));
    f[1] = -a + params.alpha4 * pow(p, 2) / (pow(params.alpha3, 2) + pow(p, 2));
}

void compute_jacobian(double p, double a, Parameters params, double jacobian[2][2]) {
    double J1 = -params.gamma - 2*params.alpha2*pow(p,3)/pow(pow(p, 2) + 1, 2) + 
                (2*params.alpha2*p/(pow(p,2) + 1))/(pow(a,2) + 1);
    double J2 = -2*a*(params.alpha1 + params.alpha2*pow(p,2)/(pow(p,2) + 1))/
                pow(pow(a, 2) + 1, 2);
    double J3 = 2*params.alpha4*p/(pow(params.alpha3,2) + pow(p,2)) - 
                2*params.alpha4*pow(p,2)*p/pow(pow(params.alpha3,2) + pow(p,2), 2);
    double J4 = -1;

    jacobian[0][0] = J1;
    jacobian[0][1] = J2;
    jacobian[1][0] = J3;
    jacobian[1][1] = J4;
}

/*    
    Licensing:

    This code is distributed under the GNU 2.0 license. 

  Modified:

    Nov 2023,XPPAUT 8.0

  Author:

    Original C version by Bard Ermentrout.

  Reference:

    Ermentrout, B., & Mahajan, A. (2003). Simulating, analyzing, and animating dynamical systems:
    a guide to XPPAUT for researchers and students. Appl. Mech. Rev., 56(4), B53-B53.

    Code reference: gear.c for void sgefa, void sgesl, void rooter
*/

void sgefa(double *a, int lda, int n, int *ipvt, int *info) {
    int i, j, k, kp1, l, nm1;
    double t;
    *info = -1; 
    nm1 = n - 1;
    if (nm1 > 0) {
        for (k = 0; k < nm1; k++) {
            kp1 = k + 1; 
            l = k;
            for (i = k + 1; i < n; i++) { 
                if (fabs(a[i * lda + k]) > fabs(a[l * lda + k])) {
                    l = i;
                }
            }
            ipvt[k] = l; 
            if (a[l * lda + k] != 0.0) {
                if (l != k) {
                    for (j = 0; j < n; j++) { 
                        t = a[l * lda + j];
                        a[l * lda + j] = a[k * lda + j];
                        a[k * lda + j] = t;
                    }
                }
                for (i = kp1; i < n; i++) {
                    a[i * lda + k] /= a[k * lda + k]; 
                    t = a[i * lda + k];
                    for (j = kp1; j < n; j++) {
                        a[i * lda + j] -= t * a[k * lda + j];
                    }
                }
            } else {
                *info = k; 
            }
        }
    }
    ipvt[n - 1] = n - 1;
}


void sgesl(double *a, int lda, int n, int *ipvt, double *b, int job) {
    int k, l;
    double t;
    if (job == 0) {  
        for (k = 0; k < n; k++) {
            l = ipvt[k];
            t = b[l];
            b[l] = b[k];
            b[k] = t;
            for (int i = k + 1; i < n; i++) {
                b[i] -= a[i * lda + k] * t;
            }
        }
        for (k = n - 1; k >= 0; k--) {
            b[k] /= a[k * lda + k];
            for (int i = 0; i < k; i++) {
                b[i] -= a[i * lda + k] * b[k];
            }
        }
    }
}



void rooter(double *x, double err, double eps, double big, double *work, int *ierr, 
    int maxit, int n, Parameters params) {
        int i, iter, ipivot[2], info;
        double *xp, *yp, *y, *dermat, *dely;
        double r;

        dermat = work;
        y = dermat + n * n;
        yp = y + n;
        xp = yp + n;
        dely = xp + n;
        
        iter = 0;
        *ierr = 0;

        while (1) {
        baker_system(x[0], x[1], params, y); 

        compute_jacobian(x[0], x[1], params, (double(*)[2]) dermat); 

        sgefa(dermat, n, n, ipivot, &info); 
        if (info != -1) {
            *ierr = 1;
            return;  
        }

        for (i = 0; i < n; i++) {
            dely[i] = y[i];
        }
        sgesl(dermat, n, n, ipivot, dely, 0); 
        r = 0.0;
        for (i = 0; i < n; i++) {
            x[i] -= dely[i]; 
            r += fabs(dely[i]); 
        }

        if (r < err) return; 

        if ((r / (double)n) > big) {
            *ierr = 1;
            return;
        }

        iter++;
        if (iter > maxit) {
            *ierr = 1;
            return;
        }
        }
}
