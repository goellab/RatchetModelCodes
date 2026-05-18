#include <time.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "compute.h"

#define GRID_SIZE 51
#define MAX_PARAMS 600000
#define MAX_ITER 1000


void analyze_parameter_set(Parameters params, FILE *bistable_file) {
    double p_values[GRID_SIZE], a_values[GRID_SIZE];
    double work[100]; double saddle_p = 0.0, saddle_a = 0.0;
    int i, j, num_steady_states = 0, has_saddle = 0;
    double steady_states[GRID_SIZE * GRID_SIZE][2];  
    int steady_count = 0;


    for (i = 0; i < GRID_SIZE; i++) {
        p_values[i] = 0.1 * i;
        a_values[i] = 0.1 * i;
    }

        for (i = 0; i < GRID_SIZE; i++) {
        for (j = 0; j < GRID_SIZE; j++) {
            double x[2] = {p_values[i], a_values[j]};
            int ierr = 0;


            rooter(x, TOLERANCE, 1e-6, 1e10, work, &ierr, MAX_ITER, 2, params);
            
            if (ierr == 0) {
                int is_new = 1;
                for (int k = 0; k < steady_count; k++) {
                    if (fabs(x[0] - steady_states[k][0]) < 1e-4 && fabs(x[1] - steady_states[k][1]) < 1e-4) {
                        is_new = 0;
                        break;
                    }
                }

                if (is_new) {
                    steady_states[steady_count][0] = x[0];
                    steady_states[steady_count][1] = x[1];
                    steady_count++;
                }
            }
        }
    }

    num_steady_states = steady_count;

    for (i = 0; i < num_steady_states; i++) {
        double jacobian[2][2];
        compute_jacobian(steady_states[i][0], steady_states[i][1], params, jacobian);
        double trace = jacobian[0][0] + jacobian[1][1];
        double det = jacobian[0][0] * jacobian[1][1] - jacobian[0][1] * jacobian[1][0];
        double discriminant = trace * trace - 4 * det;
        double lambda1 = (trace + sqrt(discriminant)) / 2.0;
        double lambda2 = (trace - sqrt(discriminant)) / 2.0;

        if (det<0 && lambda1*lambda2<0) {
            has_saddle=1;
            saddle_p = steady_states[i][0];
            saddle_a = steady_states[i][1];
            break;
        }
    }

    if (has_saddle) {
        fprintf(bistable_file, "%f,%f,%f,%f,%f,%f,%f\n", params.alpha1, params.alpha2, params.alpha3, params.alpha4, params.gamma,saddle_p, saddle_a);
    } 
}


int main(int argc, char *argv[]) {
    char input_filename[256];
    char output_filename[256];
    printf("Enter the input CSV file name: ");
    if (fgets(input_filename, sizeof(input_filename), stdin) == NULL) {
        printf("Error reading input filename\n");
        return 1;
    }
    input_filename[strcspn(input_filename, "\n")] = '\0';
    printf("Enter the output CSV file name: ");
    if (fgets(output_filename, sizeof(output_filename), stdin) == NULL) {
        printf("Error reading output filename\n");
        return 1;
    }
    output_filename[strcspn(output_filename, "\n")] = '\0';

    clock_t start, end;
    double cpu_time_used;
    start = clock();
    
    FILE *param_file = fopen(input_filename, "r");
    if (param_file == NULL) {
        printf("Error: Could not open input file '%s'\n", input_filename);
        return 1;
    }

    FILE *bistable_file = fopen(output_filename, "w");
    if (bistable_file == NULL) {
        printf("Error: Could not create output file '%s'\n", output_filename);
        fclose(param_file);
        return 1;
    }

    char line[256];
    int count = 0;

    while (fgets(line, sizeof(line), param_file) && count < MAX_PARAMS) {
        Parameters params;
        if (sscanf(line, "%lf,%lf,%lf,%lf,%lf", &params.alpha1, &params.alpha2, &params.alpha3, &params.alpha4, &params.gamma) == 5) {
            analyze_parameter_set(params, bistable_file);
            count++;
            if (count % 10 == 0) {
                printf("Processed %d parameter sets...\n", count);
            }
        }
    }
    fclose(param_file);
    fclose(bistable_file);

    printf("\nAnalysis complete!\n");
    printf("Results saved to '%s'!\n", output_filename);

    end = clock();
    cpu_time_used = ((double)(end - start)) / CLOCKS_PER_SEC;
    printf("Execution time: %.3f seconds\n", cpu_time_used);
    return 0;
}
