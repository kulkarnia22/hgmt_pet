#define _GNU_SOURCE
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
 
#include "../src/read_write.h"
#include "imager.h"
#include "../src/hgmt_structs.h"
 
#define THREADS 20
#define EXP_LOOKUP_RES 1000
#define DERIV_THRESHOLD 1e-10
 
double min_exponent = -7;
FILE *output;
FILE *lor_file;
double exp_lookup[EXP_LOOKUP_RES];
graph sensitivity;
uint iterations;
 
void add_grid(grid *cells, uint i, uint j, uint k) {
  cells->counts[i * Y_RES * Z_RES + j * Z_RES + k]++;
}
void graph_add(graph *cells, graph *add, double val) {
  for (int i = 0; i < RES; i++)
    cells->values[i] += add->values[i] * val;
}
void graph_mult(graph *cells, graph *mult) {
  for (int i = 0; i < RES; i++)
    cells->values[i] *= mult->values[i];
}
bool in_bounds(vec3d pos) {
  return (fabs(pos.x) < X_LENGTH / 2 && fabs(pos.y) < Y_LENGTH / 2 &&
          fabs(pos.z) < Z_LENGTH / 2);
}
bool add_point(grid *cells, vec3d pos) {
  if (in_bounds(pos)) {
    uint i = floor((pos.x / X_LENGTH + 0.5) * X_RES);
    uint j = floor((pos.y / Y_LENGTH + 0.5) * Y_RES);
    uint k = floor((pos.z / Z_LENGTH + 0.5) * Z_RES);
    add_grid(cells, i, j, k);
    return true;
  }
  return false;
}
void generate_image(grid *cells, graph *voxels) {
  uint total = 0;
  for (int i = 0; i < RES; i++)
    total += cells->counts[i];
  if (total == 0)
    return;
  for (int i = 0; i < RES; i++) {
    voxels->values[i] = cells->counts[i] * (double)RES / total;
    voxels->values[i] /= sensitivity.values[i];
  }
  voxels->background = 1e-6;
}
int bound_below(int num, int min) { return (num < min) ? min : num; }
int bound_above(int num, int max) { return (num > max) ? max : num; }
comp_lor get_comp_lor(lor *new_lor) {
  comp_lor new_comp;
  double det = sym_det(&new_lor->covariance);
  new_comp.new_dot = sym_scale(sym_adjucate(&new_lor->covariance), 1 / det);
  new_comp.constant = pow(2 * M_PI, -1.5) * pow(det, -0.5);
  new_comp.center = new_lor->center;
  vec3d col1 = {new_lor->covariance.xx, new_lor->covariance.xy,
                new_lor->covariance.xz};
  vec3d col2 = {new_lor->covariance.xy, new_lor->covariance.yy,
                new_lor->covariance.yz};
  vec3d col3 = {new_lor->covariance.xz, new_lor->covariance.yz,
                new_lor->covariance.zz};
  double x_range = fabs(
      col1.x * sqrt(-2 * min_exponent /
                    vec_dot(col1, sym_transform(&new_comp.new_dot, col1))));
  double y_range = fabs(
      col2.y * sqrt(-2 * min_exponent /
                    vec_dot(col2, sym_transform(&new_comp.new_dot, col2))));
  double z_range = fabs(
      col3.z * sqrt(-2 * min_exponent /
                    vec_dot(col3, sym_transform(&new_comp.new_dot, col3))));
  int i_left = floor(((new_comp.center.x - x_range) / X_LENGTH + 0.5) * X_RES);
  int i_right = floor(((new_comp.center.x + x_range) / X_LENGTH + 0.5) * X_RES);
  int j_left = floor(((new_comp.center.y - y_range) / Y_LENGTH + 0.5) * Y_RES);
  int j_right = floor(((new_comp.center.y + y_range) / Y_LENGTH + 0.5) * Y_RES);
  int k_left = floor(((new_comp.center.z - z_range) / Z_LENGTH + 0.5) * Z_RES);
  int k_right = floor(((new_comp.center.z + z_range) / Z_LENGTH + 0.5) * Z_RES);
  new_comp.i_left = bound_below(i_left, 0);
  new_comp.i_right = bound_above(i_right, X_RES - 1);
  new_comp.j_left = bound_below(j_left, 0);
  new_comp.j_right = bound_above(j_right, Y_RES - 1);
  new_comp.k_left = bound_below(k_left, 0);
  new_comp.k_right = bound_above(k_right, Z_RES - 1);
  return new_comp;
}
double fastexp(double x) {
  if (x < min_exponent)
    return 0;
  double pos = -(x - min_exponent) * EXP_LOOKUP_RES / min_exponent;
  uint top = ceil(pos);
  uint bottom = floor(pos);
  double weight = pos - (int)pos;
  return weight * exp_lookup[top] + (1 - weight) * exp_lookup[bottom];
}
 
void normalize(graph *cells) {
  double total = 0;
  for (int i = 0; i < RES; i++)
    total += cells->values[i];
  if (total == 0)
    return;
  double scale = ((double)RES) / total;
  for (int i = 0; i < RES; i++)
    cells->values[i] *= scale;
}
 
void *worker(void *arg) {
  thread_data *data = (thread_data *)arg;
  graph *result = (graph *)calloc(1, sizeof(graph));
  double one_over_likelihood_sum = 0;
 
  double x_const = X_LENGTH * (0.5 / X_RES - 0.5);
  double y_const = Y_LENGTH * (0.5 / Y_RES - 0.5);
  double z_const = Z_LENGTH * (0.5 / Z_RES - 0.5);
  double x_increment = ((double)X_LENGTH / X_RES);
  double y_increment = ((double)Y_LENGTH / Y_RES);
  double z_increment = ((double)Z_LENGTH / Z_RES);
 
  // Preallocate buffers once per thread — no malloc/free inside LOR loop
  int max_bbox = X_RES * Y_RES * Z_RES;
  double *derivs  = (double *)malloc(max_bbox * sizeof(double));
  int    *indices = (int    *)malloc(max_bbox * sizeof(int));
 
  for (int r = 0; r < data->num_lors; r++) {
    comp_lor *current_lor = &data->data[r];
    double likelihood = 0;
    int count = 0;
 
    // Incremental coordinate computation — avoids multiply per voxel
    double x = x_const + current_lor->i_left * x_increment;
    for (int i = current_lor->i_left; i <= current_lor->i_right; i++, x += x_increment) {
      double y = y_const + current_lor->j_left * y_increment;
      for (int j = current_lor->j_left; j <= current_lor->j_right; j++, y += y_increment) {
        double z = z_const + current_lor->k_left * z_increment;
        for (int k = current_lor->k_left; k <= current_lor->k_right; k++, z += z_increment) {
          int h = i * Y_RES * Z_RES + j * Z_RES + k;
          vec3d displacement = vec_sub(three_vec(x, y, z), current_lor->center);
          double exponent =
              -0.5 * vec_dot(displacement, sym_transform(&current_lor->new_dot,
                                                         displacement));
          double derivative = current_lor->constant * fastexp(exponent);
 
          // Skip negligible derivatives to save accumulation work
          if (derivative < DERIV_THRESHOLD) continue;
 
          likelihood += derivative * data->current_image->values[h];
          derivs[count]  = derivative;
          indices[count] = h;
          count++;
        }
      }
    }
 
    likelihood += data->current_image->background;
 
    if (likelihood > 1e-9) {
      double one_over_likelihood = 1.0 / likelihood;
      for (int s = 0; s < count; s++)
        result->values[indices[s]] += derivs[s] * one_over_likelihood;
      one_over_likelihood_sum += one_over_likelihood;
    }
  }
 
  free(derivs);
  free(indices);
  result->background = one_over_likelihood_sum;
  return (void *)result;
}
 
int main(int argc, char **argv) {
  char **flags = get_flags(argc, argv);
  char **args = get_args(argc, argv);
  for (int i = 0; i < num_flags(argc, argv); i++) {
    if (strcmp(flags[i], "-h") == 0) {
      printf("Usage: ./imager [lor_file_location.lor] [output_directory] "
             "[iterations]\n");
      exit(0);
    }
  }
  if (num_args(argc, argv) != 3) {
    printf("Incorrect number of arguments, three arguments required.\n");
    printf("Use the -h command to get options.\n");
    exit(1);
  }
  iterations = strtoul(args[2], NULL, 10);
 
  lor_file = fopen(args[0], "rb");
  char *filename;
  asprintf(&filename, "%simage_nema_iq_1st100k_truthtest.voxels", args[1]);
  output = fopen(filename, "wb");
  free(filename);
 
  // Allocate large structs on heap
  grid  *cells       = (grid  *)calloc(1, sizeof(grid));
  graph *voxels      = (graph *)calloc(1, sizeof(graph));
  graph *prev_voxels = (graph *)calloc(1, sizeof(graph));
 
  for (int i = 0; i < EXP_LOOKUP_RES; i++) {
    double val = min_exponent - i * min_exponent / (EXP_LOOKUP_RES - 1);
    exp_lookup[i] = exp(val);
  }
  for (int i = 0; i < RES; i++)
    sensitivity.values[i] = 1;
 
  print_double(X_LENGTH, output);
  print_double(Y_LENGTH, output);
  print_double(Z_LENGTH, output);
  print_int(iterations + 1, output);
  print_int(X_RES, output);
  print_int(Y_RES, output);
  print_int(Z_RES, output);
 
  lor new_lor;
  uint num_lors  = 0;
  uint num_comps = 0;
  printf("First pass, creating heatmap as first guess...\n");
  //printf("X_RES = %d | Y_RES = %d | Z_RES = %d\n", X_RES, Y_RES, Z_RES);
  printf("X_LENGTH = %.1f | Y_LENGTH = %.1f | Z_LENGTH = %.1f cm\n",
         X_LENGTH, Y_LENGTH, Z_LENGTH);
 
  while (true) {
    if (!read_lor(&new_lor, lor_file))
      break;
    if (add_point(cells, new_lor.center))
      num_comps++;
    num_lors++;
  }
  generate_image(cells, voxels);

    uint max_index = 0;
    uint max_count = 0;

    for (uint h = 0; h < RES; h++) {
        if (cells->counts[h] > max_count) {
            max_count = cells->counts[h];
            max_index = h;
        }
    }

    uint max_i = max_index / (Y_RES * Z_RES);
    uint remainder = max_index % (Y_RES * Z_RES);
    uint max_j = remainder / Z_RES;
    uint max_k = remainder % Z_RES;

    double max_x =
        X_LENGTH * (((double)max_i + 0.5) / X_RES - 0.5);

    double max_y =
        Y_LENGTH * (((double)max_j + 0.5) / Y_RES - 0.5);

    double max_z =
        Z_LENGTH * (((double)max_k + 0.5) / Z_RES - 0.5);

    printf("Raw histogram total: %u\n", num_comps);
    printf("Maximum raw voxel count: %u\n", max_count);
    printf("Maximum voxel index: (%u, %u, %u)\n",
        max_i, max_j, max_k);
    printf("Maximum voxel center: (%f, %f, %f) cm\n",
        max_x, max_y, max_z);
    printf("Maximum normalized value: %f\n",
        voxels->values[max_index]);

    double voxel_sum = 0.0;

    for (uint h = 0; h < RES; h++)
        voxel_sum += voxels->values[h];

printf("Sum of voxel values: %.12f\n", voxel_sum);
printf("Expected sum RES: %d\n", RES);
 
  printf("Total LORs: %u | In-bounds: %u\n", num_lors, num_comps);
  printf("Initializing threads...\n");
 
  thread_data data[THREADS];
  for (int i = 0; i < THREADS; i++) {
    data[i].num_lors = num_comps / THREADS + (i < num_comps % THREADS);
    data[i].data = malloc(data[i].num_lors * sizeof(comp_lor));
    data[i].current_image = voxels;
  }
  rewind(lor_file);
  uint idx = 0;
  for (uint i = 0; i < num_lors; i++) {
    read_lor(&new_lor, lor_file);
    if (in_bounds(new_lor.center)) {
      int thread = idx % THREADS;
      int index_in_thread = idx / THREADS;
      data[thread].data[index_in_thread] = get_comp_lor(&new_lor);
      idx++;
    }
  }
 
  int iteration = 0;
  double change = INFINITY;
 
  printf("Starting convergence loop...\n\n");
  fwrite(voxels->values, sizeof(double), RES, output);
  for (int i = 0; i < iterations; i++) {
    // --- E-Step ---
    memcpy(prev_voxels->values, voxels->values, RES * sizeof(double));
 
    pthread_t threads[THREADS];
    for (int j = 0; j < THREADS; j++)
      pthread_create(&threads[j], NULL, worker, &data[j]);
 
    graph *thread_results[THREADS] = {0};
    graph *complete_expectation = (graph *)calloc(1, sizeof(graph));
    double total_background_update_sum = 0;
 
    for (int j = 0; j < THREADS; j++) {
      pthread_join(threads[j], (void *)&thread_results[j]);
      if (thread_results[j] != NULL) {
        graph_add(complete_expectation, thread_results[j], 1.0);
        total_background_update_sum += thread_results[j]->background;
        free(thread_results[j]);
      }
    }
 
    // --- M-Step ---
    graph_mult(voxels, complete_expectation);
    graph_mult(voxels, &sensitivity);
    free(complete_expectation);
 
    voxels->background =
        voxels->background * total_background_update_sum / num_comps;
 
    normalize(voxels);
 
    double total_diff = 0;
    for (int r = 0; r < RES; r++)
      total_diff += fabs(voxels->values[r] - prev_voxels->values[r]);
    change = total_diff / RES;
    iteration++;
    printf("Iteration %i/%i | Change (MAE): %e | Background: %e\n",
           iteration, iterations, change, voxels->background);
 
    fwrite(voxels->values, sizeof(double), RES, output);
  }
 
  printf("\n--- Run Finished ---\n");
  printf("Final image data saved.\n");
 
  for (int i = 0; i < THREADS; i++)
    free(data[i].data);
  free(cells);
  free(voxels);
  free(prev_voxels);
  fclose(lor_file);
  fclose(output);
  return 0;
}

/*#define _GNU_SOURCE
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
 
#include "../src/read_write.h"
#include "imager.h"
#include "../src/hgmt_structs.h"
 
#define THREADS 20
#define EXP_LOOKUP_RES 1000
#define DERIV_THRESHOLD 1e-10
 
// Minimum raw sensitivity value below which a voxel is considered
// outside the scanner FOV and zeroed out. Set to a small absolute
// value — voxels inside the phantom will have sensitivity many orders
// of magnitude above this.
#define SENS_THRESHOLD 1e-30
 
double min_exponent = -7;
FILE *output;
FILE *lor_file;
double exp_lookup[EXP_LOOKUP_RES];
graph sensitivity;
uint iterations;
 
void add_grid(grid *cells, uint i, uint j, uint k) {
  cells->counts[i * Y_RES * Z_RES + j * Z_RES + k]++;
}
void graph_add(graph *cells, graph *add, double val) {
  for (int i = 0; i < RES; i++)
    cells->values[i] += add->values[i] * val;
}
void graph_mult(graph *cells, graph *mult) {
  for (int i = 0; i < RES; i++)
    cells->values[i] *= mult->values[i];
}
bool in_bounds(vec3d pos) {
  return (fabs(pos.x) < X_LENGTH / 2 && fabs(pos.y) < Y_LENGTH / 2 &&
          fabs(pos.z) < Z_LENGTH / 2);
}
bool add_point(grid *cells, vec3d pos) {
  if (in_bounds(pos)) {
    uint i = floor((pos.x / X_LENGTH + 0.5) * X_RES);
    uint j = floor((pos.y / Y_LENGTH + 0.5) * Y_RES);
    uint k = floor((pos.z / Z_LENGTH + 0.5) * Z_RES);
    add_grid(cells, i, j, k);
    return true;
  }
  return false;
}
 

void generate_image(grid *cells, graph *voxels) {
  uint total = 0;
  for (int i = 0; i < RES; i++)
    total += cells->counts[i];
  if (total == 0)
    return;
  for (int i = 0; i < RES; i++) {
    voxels->values[i] = cells->counts[i] * (double)RES / total;
    voxels->values[i] /= sensitivity.values[i];
  }
  voxels->background = 1e-6;
}
 
int bound_below(int num, int min) { return (num < min) ? min : num; }
int bound_above(int num, int max) { return (num > max) ? max : num; }
comp_lor get_comp_lor(lor *new_lor) {
  comp_lor new_comp;
  double det = sym_det(&new_lor->covariance);
  new_comp.new_dot = sym_scale(sym_adjucate(&new_lor->covariance), 1 / det);
  new_comp.constant = pow(2 * M_PI, -1.5) * pow(det, -0.5);
  new_comp.center = new_lor->center;
  vec3d col1 = {new_lor->covariance.xx, new_lor->covariance.xy,
                new_lor->covariance.xz};
  vec3d col2 = {new_lor->covariance.xy, new_lor->covariance.yy,
                new_lor->covariance.yz};
  vec3d col3 = {new_lor->covariance.xz, new_lor->covariance.yz,
                new_lor->covariance.zz};
  double x_range = fabs(
      col1.x * sqrt(-2 * min_exponent /
                    vec_dot(col1, sym_transform(&new_comp.new_dot, col1))));
  double y_range = fabs(
      col2.y * sqrt(-2 * min_exponent /
                    vec_dot(col2, sym_transform(&new_comp.new_dot, col2))));
  double z_range = fabs(
      col3.z * sqrt(-2 * min_exponent /
                    vec_dot(col3, sym_transform(&new_comp.new_dot, col3))));
  int i_left = floor(((new_comp.center.x - x_range) / X_LENGTH + 0.5) * X_RES);
  int i_right = floor(((new_comp.center.x + x_range) / X_LENGTH + 0.5) * X_RES);
  int j_left = floor(((new_comp.center.y - y_range) / Y_LENGTH + 0.5) * Y_RES);
  int j_right = floor(((new_comp.center.y + y_range) / Y_LENGTH + 0.5) * Y_RES);
  int k_left = floor(((new_comp.center.z - z_range) / Z_LENGTH + 0.5) * Z_RES);
  int k_right = floor(((new_comp.center.z + z_range) / Z_LENGTH + 0.5) * Z_RES);
  new_comp.i_left = bound_below(i_left, 0);
  new_comp.i_right = bound_above(i_right, X_RES - 1);
  new_comp.j_left = bound_below(j_left, 0);
  new_comp.j_right = bound_above(j_right, Y_RES - 1);
  new_comp.k_left = bound_below(k_left, 0);
  new_comp.k_right = bound_above(k_right, Z_RES - 1);
  return new_comp;
}
 
double fastexp(double x) {
  if (x < min_exponent)
    return 0;
  double pos = -(x - min_exponent) * EXP_LOOKUP_RES / min_exponent;
  uint top = ceil(pos);
  uint bottom = floor(pos);
  double weight = pos - (int)pos;
  return weight * exp_lookup[top] + (1 - weight) * exp_lookup[bottom];
}
 
void normalize(graph *cells) {
  double total = 0;
  for (int i = 0; i < RES; i++)
    total += cells->values[i];
  if (total == 0)
    return;
  double scale = ((double)RES) / total;
  for (int i = 0; i < RES; i++)
    cells->values[i] *= scale;
}
 
// Computes s_j = sum_i a_ij by forward projecting a uniform image.
// Uses raw (unnormalized) sensitivity values so the absolute scale
// is preserved for thresholding.
void *sensitivity_worker(void *arg) {
  thread_data *data = (thread_data *)arg;
  graph *result = (graph *)calloc(1, sizeof(graph));
 
  double x_const = X_LENGTH * (0.5 / X_RES - 0.5);
  double y_const = Y_LENGTH * (0.5 / Y_RES - 0.5);
  double z_const = Z_LENGTH * (0.5 / Z_RES - 0.5);
  double x_increment = (double)X_LENGTH / X_RES;
  double y_increment = (double)Y_LENGTH / Y_RES;
  double z_increment = (double)Z_LENGTH / Z_RES;
 
  for (int r = 0; r < data->num_lors; r++) {
    comp_lor *current_lor = &data->data[r];
 
    double x = x_const + current_lor->i_left * x_increment;
    for (int i = current_lor->i_left; i <= current_lor->i_right; i++, x += x_increment) {
      double y = y_const + current_lor->j_left * y_increment;
      for (int j = current_lor->j_left; j <= current_lor->j_right; j++, y += y_increment) {
        double z = z_const + current_lor->k_left * z_increment;
        for (int k = current_lor->k_left; k <= current_lor->k_right; k++, z += z_increment) {
          vec3d displacement = vec_sub(three_vec(x, y, z), current_lor->center);
          double exponent = -0.5 * vec_dot(displacement,
                               sym_transform(&current_lor->new_dot, displacement));
          double val = current_lor->constant * fastexp(exponent);
          if (val < DERIV_THRESHOLD) continue;
          int h = i * Y_RES * Z_RES + j * Z_RES + k;
          result->values[h] += val;
        }
      }
    }
  }
  return (void *)result;
}
 
void *worker(void *arg) {
  thread_data *data = (thread_data *)arg;
  graph *result = (graph *)calloc(1, sizeof(graph));
  double one_over_likelihood_sum = 0;
 
  double x_const = X_LENGTH * (0.5 / X_RES - 0.5);
  double y_const = Y_LENGTH * (0.5 / Y_RES - 0.5);
  double z_const = Z_LENGTH * (0.5 / Z_RES - 0.5);
  double x_increment = ((double)X_LENGTH / X_RES);
  double y_increment = ((double)Y_LENGTH / Y_RES);
  double z_increment = ((double)Z_LENGTH / Z_RES);
 
  int max_bbox = X_RES * Y_RES * Z_RES;
  double *derivs  = (double *)malloc(max_bbox * sizeof(double));
  int    *indices = (int    *)malloc(max_bbox * sizeof(int));
 
  for (int r = 0; r < data->num_lors; r++) {
    comp_lor *current_lor = &data->data[r];
    double likelihood = 0;
    int count = 0;
 
    double x = x_const + current_lor->i_left * x_increment;
    for (int i = current_lor->i_left; i <= current_lor->i_right; i++, x += x_increment) {
      double y = y_const + current_lor->j_left * y_increment;
      for (int j = current_lor->j_left; j <= current_lor->j_right; j++, y += y_increment) {
        double z = z_const + current_lor->k_left * z_increment;
        for (int k = current_lor->k_left; k <= current_lor->k_right; k++, z += z_increment) {
          int h = i * Y_RES * Z_RES + j * Z_RES + k;
          vec3d displacement = vec_sub(three_vec(x, y, z), current_lor->center);
          double exponent =
              -0.5 * vec_dot(displacement, sym_transform(&current_lor->new_dot,
                                                         displacement));
          double derivative = current_lor->constant * fastexp(exponent);
 
          if (derivative < DERIV_THRESHOLD) continue;
 
          likelihood += derivative * data->current_image->values[h];
          derivs[count]  = derivative;
          indices[count] = h;
          count++;
        }
      }
    }
 
    likelihood += data->current_image->background;
 
    if (likelihood > 1e-9) {
      double one_over_likelihood = 1.0 / likelihood;
      for (int s = 0; s < count; s++)
        result->values[indices[s]] += derivs[s] * one_over_likelihood;
      one_over_likelihood_sum += one_over_likelihood;
    }
  }
 
  free(derivs);
  free(indices);
  result->background = one_over_likelihood_sum;
  return (void *)result;
}
 
int main(int argc, char **argv) {
  char **flags = get_flags(argc, argv);
  char **args = get_args(argc, argv);
  for (int i = 0; i < num_flags(argc, argv); i++) {
    if (strcmp(flags[i], "-h") == 0) {
      printf("Usage: ./imager [lor_file_location.lor] [output_directory] "
             "[iterations]\n");
      exit(0);
    }
  }
  if (num_args(argc, argv) != 3) {
    printf("Incorrect number of arguments, three arguments required.\n");
    printf("Use the -h command to get options.\n");
    exit(1);
  }
  iterations = strtoul(args[2], NULL, 10);
 
  lor_file = fopen(args[0], "rb");
  char *filename;
  asprintf(&filename, "%simage_nema_iq_1st100best.voxels", args[1]);
  output = fopen(filename, "wb");
  free(filename);
 
  grid  *cells       = (grid  *)calloc(1, sizeof(grid));
  graph *voxels      = (graph *)calloc(1, sizeof(graph));
  graph *prev_voxels = (graph *)calloc(1, sizeof(graph));
 
  for (int i = 0; i < EXP_LOOKUP_RES; i++) {
    double val = min_exponent - i * min_exponent / (EXP_LOOKUP_RES - 1);
    exp_lookup[i] = exp(val);
  }
 
  // Initialize sensitivity to zero for accumulation.
  memset(sensitivity.values, 0, sizeof(sensitivity.values));
 
  print_double(X_LENGTH, output);
  print_double(Y_LENGTH, output);
  print_double(Z_LENGTH, output);
  print_int(iterations + 1, output);
  print_int(X_RES, output);
  print_int(Y_RES, output);
  print_int(Z_RES, output);
 
  lor new_lor;
  uint num_lors  = 0;
  uint num_comps = 0;
  printf("First pass, creating heatmap as first guess...\n");
  printf("X_LENGTH = %.1f | Y_LENGTH = %.1f | Z_LENGTH = %.1f cm\n",
         X_LENGTH, Y_LENGTH, Z_LENGTH);
 
  while (true) {
    if (!read_lor(&new_lor, lor_file))
      break;
    if (add_point(cells, new_lor.center))
      num_comps++;
    num_lors++;
  }
 
  printf("Total LORs: %u | In-bounds: %u\n", num_lors, num_comps);
  printf("Initializing threads...\n");
 
  thread_data data[THREADS];
  for (int i = 0; i < THREADS; i++) {
    data[i].num_lors = num_comps / THREADS + (i < num_comps % THREADS);
    data[i].data = malloc(data[i].num_lors * sizeof(comp_lor));
    data[i].current_image = voxels;
  }
  rewind(lor_file);
  uint idx = 0;
  for (uint i = 0; i < num_lors; i++) {
    read_lor(&new_lor, lor_file);
    if (in_bounds(new_lor.center)) {
      int thread = idx % THREADS;
      int index_in_thread = idx / THREADS;
      data[thread].data[index_in_thread] = get_comp_lor(&new_lor);
      idx++;
    }
  }
 
  // Compute raw sensitivity s_j = sum_i a_ij via forward projection.
  // Raw values are used directly — no normalization — so the absolute
  // scale is preserved for the SENS_THRESHOLD comparison.
  printf("Computing sensitivity...\n");
  pthread_t sens_threads[THREADS];
  for (int j = 0; j < THREADS; j++)
    pthread_create(&sens_threads[j], NULL, sensitivity_worker, &data[j]);
 
  for (int j = 0; j < THREADS; j++) {
    graph *partial = NULL;
    pthread_join(sens_threads[j], (void **)&partial);
    if (partial) {
      graph_add(&sensitivity, partial, 1.0);
      free(partial);
    }
  }
 
  // Print sensitivity range for diagnostics.
  double sens_min = INFINITY, sens_max = 0, sens_mean = 0;
  int sens_nonzero = 0;
  for (int i = 0; i < RES; i++) {
    if (sensitivity.values[i] > SENS_THRESHOLD) {
      if (sensitivity.values[i] < sens_min) sens_min = sensitivity.values[i];
      if (sensitivity.values[i] > sens_max) sens_max = sensitivity.values[i];
      sens_mean += sensitivity.values[i];
      sens_nonzero++;
    }
  }
  sens_mean /= sens_nonzero;
  printf("Sensitivity: min=%e max=%e mean=%e nonzero_voxels=%d\n",
         sens_min, sens_max, sens_mean, sens_nonzero);
 
  // Build sensitivity-corrected initial image.
  generate_image(cells, voxels);
  printf("Starting convergence loop...\n\n");
 
  fwrite(voxels->values, sizeof(double), RES, output);
  for (int i = 0; i < iterations; i++) {
    memcpy(prev_voxels->values, voxels->values, RES * sizeof(double));
 
    pthread_t threads[THREADS];
    for (int j = 0; j < THREADS; j++)
      pthread_create(&threads[j], NULL, worker, &data[j]);
 
    graph *thread_results[THREADS] = {0};
    graph *complete_expectation = (graph *)calloc(1, sizeof(graph));
    double total_background_update_sum = 0;
 
    for (int j = 0; j < THREADS; j++) {
      pthread_join(threads[j], (void *)&thread_results[j]);
      if (thread_results[j] != NULL) {
        graph_add(complete_expectation, thread_results[j], 1.0);
        total_background_update_sum += thread_results[j]->background;
        free(thread_results[j]);
      }
    }
 
    // M-step: lambda_new = lambda_old * E / s_j
    // Voxels below SENS_THRESHOLD are outside the FOV and zeroed.
    graph_mult(voxels, complete_expectation);
    free(complete_expectation);
 
    for (int r = 0; r < RES; r++) {
        if (sensitivity.values[r] > SENS_THRESHOLD){
            voxels->values[r] /= sensitivity.values[r];
        }
        else{
            voxels->values[r] = 0;
        }
 
    }
 
    voxels->background =
        voxels->background * total_background_update_sum / num_comps;
 
    normalize(voxels);
 
    double total_diff = 0;
    for (int r = 0; r < RES; r++)
      total_diff += fabs(voxels->values[r] - prev_voxels->values[r]);
    double change = total_diff / RES;
    int iteration = i + 1;
    printf("Iteration %i/%i | Change (MAE): %e | Background: %e\n",
           iteration, iterations, change, voxels->background);
 
    fwrite(voxels->values, sizeof(double), RES, output);
  }
 
  printf("\n--- Run Finished ---\n");
  printf("Final image data saved.\n");
 
  for (int i = 0; i < THREADS; i++)
    free(data[i].data);
  free(cells);
  free(voxels);
  free(prev_voxels);
  fclose(lor_file);
  fclose(output);
  return 0;
}*/

