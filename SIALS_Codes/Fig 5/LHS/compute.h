#ifndef COMPUTE_H
#define COMPUTE_H

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MAX_ITER 1000  
#define STEP 0.01       
#define TOLERANCE 1e-6


typedef struct {
    double alpha1;
    double alpha2;
    double alpha3;
    double alpha4;
    double gamma;
} Parameters;


void baker_system(double p, double a, Parameters params, double f[2]);
void compute_jacobian(double p, double a, Parameters params, double jacobian[2][2]);
void sgefa(double *a, int lda, int n, int *ipvt, int *info);
void sgesl(double *a, int lda, int n, int *ipvt, double *b, int job);
void rooter(double *x, double err, double eps, double big, double *work, int *ierr, 
            int maxit, int n, Parameters params);

#endif



// void eigen(int n, double *a, double *ev, double *work, int *ierr);
// void orthesx(int n, int low, int igh, double *h, double *ort);
// void hqrx(int n, int low, int igh, double *h, double *ev, int *ierr);