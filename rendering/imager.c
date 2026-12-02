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
  asprintf(&filename, "%simage_mini_derenzo_check.voxels", args[1]);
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
  printf("X_RES = %d | Y_RES = %d | Z_RES = %d\n", X_RES, Y_RES, Z_RES);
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
#include <errno.h>
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/read_write.h"
#include "imager.h"
#include "../src/hgmt_structs.h"

#define THREADS 20
#define EXP_LOOKUP_RES 1000
#define DERIV_THRESHOLD 1e-10
#define CALIBRATION_RADIUS_CM 15.0
#define CALIBRATION_HALF_LENGTH_CM 9.0
#define MIN_RELATIVE_SENSITIVITY 0.05

double min_exponent = -7.0;
double exp_lookup[EXP_LOOKUP_RES];
bool phantom_mask[RES];

static size_t voxel_index(uint i, uint j, uint k) {
  return (size_t)i * Y_RES * Z_RES + (size_t)j * Z_RES + k;
}

static vec3d voxel_center(uint i, uint j, uint k) {
  vec3d p;
  p.x = X_LENGTH * (((double)i + 0.5) / X_RES - 0.5);
  p.y = Y_LENGTH * (((double)j + 0.5) / Y_RES - 0.5);
  p.z = Z_LENGTH * (((double)k + 0.5) / Z_RES - 0.5);
  return p;
}

static bool in_image_bounds(vec3d p) {
  return fabs(p.x) < X_LENGTH / 2.0 &&
         fabs(p.y) < Y_LENGTH / 2.0 &&
         fabs(p.z) < Z_LENGTH / 2.0;
}

static bool in_phantom(vec3d p) {
  return p.x * p.x + p.y * p.y <
             CALIBRATION_RADIUS_CM * CALIBRATION_RADIUS_CM &&
         fabs(p.z) < CALIBRATION_HALF_LENGTH_CM;
}

static void build_phantom_mask(void) {
  size_t n = 0;
  for (uint i = 0; i < X_RES; i++) {
    for (uint j = 0; j < Y_RES; j++) {
      for (uint k = 0; k < Z_RES; k++) {
        size_t h = voxel_index(i, j, k);
        vec3d p = voxel_center(i, j, k);
        phantom_mask[h] = in_image_bounds(p) && in_phantom(p);
        if (phantom_mask[h]) n++;
      }
    }
  }
  printf("Geometric phantom-mask voxels: %zu\n", n);
}

static bool point_to_index(vec3d p, size_t *h_out) {
  if (!in_image_bounds(p) || !in_phantom(p)) return false;

  uint i = (uint)floor((p.x / X_LENGTH + 0.5) * X_RES);
  uint j = (uint)floor((p.y / Y_LENGTH + 0.5) * Y_RES);
  uint k = (uint)floor((p.z / Z_LENGTH + 0.5) * Z_RES);

  if (i >= X_RES || j >= Y_RES || k >= Z_RES) return false;

  size_t h = voxel_index(i, j, k);
  if (!phantom_mask[h]) return false;

  *h_out = h;
  return true;
}

static void graph_add(graph *dst, const graph *src) {
  for (size_t h = 0; h < RES; h++) dst->values[h] += src->values[h];
}

static void graph_mult(graph *dst, const graph *src) {
  for (size_t h = 0; h < RES; h++) dst->values[h] *= src->values[h];
}

static bool normalize_over_phantom(graph *image) {
  double sum = 0.0;
  size_t count = 0;

  for (size_t h = 0; h < RES; h++) {
    if (phantom_mask[h]) {
      sum += image->values[h];
      count++;
    } else {
      image->values[h] = 0.0;
    }
  }

  if (count == 0 || !(sum > 0.0) || !isfinite(sum)) return false;

  double scale = (double)count / sum;
  for (size_t h = 0; h < RES; h++) {
    if (phantom_mask[h]) image->values[h] *= scale;
  }
  return true;
}

static int bound_below(int value, int minimum) {
  return value < minimum ? minimum : value;
}

static int bound_above(int value, int maximum) {
  return value > maximum ? maximum : value;
}

static comp_lor get_comp_lor(lor *input) {
  comp_lor out;
  double det = sym_det(&input->covariance);

  if (!(det > 0.0) || !isfinite(det)) {
    fprintf(stderr,
            "Invalid covariance determinant %.17g at (%.6f, %.6f, %.6f).\n",
            det, input->center.x, input->center.y, input->center.z);
    exit(EXIT_FAILURE);
  }

  out.new_dot = sym_scale(sym_adjucate(&input->covariance), 1.0 / det);
  out.constant = pow(2.0 * M_PI, -1.5) * pow(det, -0.5);
  out.center = input->center;

  vec3d c1 = {input->covariance.xx, input->covariance.xy,
              input->covariance.xz};
  vec3d c2 = {input->covariance.xy, input->covariance.yy,
              input->covariance.yz};
  vec3d c3 = {input->covariance.xz, input->covariance.yz,
              input->covariance.zz};

  double dx = vec_dot(c1, sym_transform(&out.new_dot, c1));
  double dy = vec_dot(c2, sym_transform(&out.new_dot, c2));
  double dz = vec_dot(c3, sym_transform(&out.new_dot, c3));

  if (!(dx > 0.0) || !(dy > 0.0) || !(dz > 0.0)) {
    fprintf(stderr, "Invalid covariance range denominator.\n");
    exit(EXIT_FAILURE);
  }

  double xr = fabs(c1.x * sqrt(-2.0 * min_exponent / dx));
  double yr = fabs(c2.y * sqrt(-2.0 * min_exponent / dy));
  double zr = fabs(c3.z * sqrt(-2.0 * min_exponent / dz));

  int il = floor(((out.center.x - xr) / X_LENGTH + 0.5) * X_RES);
  int ir = floor(((out.center.x + xr) / X_LENGTH + 0.5) * X_RES);
  int jl = floor(((out.center.y - yr) / Y_LENGTH + 0.5) * Y_RES);
  int jr = floor(((out.center.y + yr) / Y_LENGTH + 0.5) * Y_RES);
  int kl = floor(((out.center.z - zr) / Z_LENGTH + 0.5) * Z_RES);
  int kr = floor(((out.center.z + zr) / Z_LENGTH + 0.5) * Z_RES);

  out.i_left = bound_below(il, 0);
  out.i_right = bound_above(ir, X_RES - 1);
  out.j_left = bound_below(jl, 0);
  out.j_right = bound_above(jr, Y_RES - 1);
  out.k_left = bound_below(kl, 0);
  out.k_right = bound_above(kr, Z_RES - 1);
  return out;
}

static double fastexp(double x) {
  if (x < min_exponent) return 0.0;

  double pos = -(x - min_exponent) * EXP_LOOKUP_RES / min_exponent;
  if (pos <= 0.0) return exp_lookup[0];
  if (pos >= EXP_LOOKUP_RES - 1) return exp_lookup[EXP_LOOKUP_RES - 1];

  uint top = (uint)ceil(pos);
  uint bottom = (uint)floor(pos);
  double w = pos - floor(pos);
  return w * exp_lookup[top] + (1.0 - w) * exp_lookup[bottom];
}

static void *worker(void *arg) {
  thread_data *data = (thread_data *)arg;
  graph *result = calloc(1, sizeof(graph));
  if (result == NULL) return NULL;

  const double x0 = X_LENGTH * (0.5 / X_RES - 0.5);
  const double y0 = Y_LENGTH * (0.5 / Y_RES - 0.5);
  const double z0 = Z_LENGTH * (0.5 / Z_RES - 0.5);
  const double dx = (double)X_LENGTH / X_RES;
  const double dy = (double)Y_LENGTH / Y_RES;
  const double dz = (double)Z_LENGTH / Z_RES;

  double *derivs = malloc((size_t)RES * sizeof(double));
  int *indices = malloc((size_t)RES * sizeof(int));
  if (derivs == NULL || indices == NULL) {
    free(derivs);
    free(indices);
    free(result);
    return NULL;
  }

  double inverse_likelihood_sum = 0.0;

  for (uint r = 0; r < data->num_lors; r++) {
    comp_lor *cl = &data->data[r];
    double likelihood = 0.0;
    size_t count = 0;
    double x = x0 + cl->i_left * dx;

    for (int i = cl->i_left; i <= cl->i_right; i++, x += dx) {
      double y = y0 + cl->j_left * dy;
      for (int j = cl->j_left; j <= cl->j_right; j++, y += dy) {
        double z = z0 + cl->k_left * dz;
        for (int k = cl->k_left; k <= cl->k_right; k++, z += dz) {
          size_t h = voxel_index((uint)i, (uint)j, (uint)k);
          if (!phantom_mask[h]) continue;

          vec3d d = vec_sub(three_vec(x, y, z), cl->center);
          double exponent =
              -0.5 * vec_dot(d, sym_transform(&cl->new_dot, d));
          double derivative = cl->constant * fastexp(exponent);
          if (derivative < DERIV_THRESHOLD) continue;

          likelihood += derivative * data->current_image->values[h];
          derivs[count] = derivative;
          indices[count] = (int)h;
          count++;
        }
      }
    }

    likelihood += data->current_image->background;
    if (likelihood > 1e-9) {
      double inv = 1.0 / likelihood;
      for (size_t s = 0; s < count; s++)
        result->values[indices[s]] += derivs[s] * inv;
      inverse_likelihood_sum += inv;
    }
  }

  free(derivs);
  free(indices);
  result->background = inverse_likelihood_sum;
  return result;
}

static bool write_header(FILE *file, uint image_count) {
  if (file == NULL) return false;
  print_double(X_LENGTH, file);
  print_double(Y_LENGTH, file);
  print_double(Z_LENGTH, file);
  print_int(image_count, file);
  print_int(X_RES, file);
  print_int(Y_RES, file);
  print_int(Z_RES, file);
  return !ferror(file);
}

static bool write_image(FILE *file, const graph *image) {
  return fwrite(image->values, sizeof(double), RES, file) == RES;
}

static graph *reconstruct(FILE *lor_file, uint iterations,
                          FILE *series_file, const char *label) {
  grid *center_counts = calloc(1, sizeof(grid));
  graph *image = calloc(1, sizeof(graph));
  graph *previous = calloc(1, sizeof(graph));
  if (center_counts == NULL || image == NULL || previous == NULL) {
    free(center_counts);
    free(image);
    free(previous);
    return NULL;
  }

  lor current;
  uint64_t total = 0;
  uint64_t accepted = 0;

  rewind(lor_file);
  while (read_lor(&current, lor_file)) {
    total++;
    size_t h;
    if (point_to_index(current.center, &h)) {
      center_counts->counts[h]++;
      accepted++;
    }
  }

  if (accepted == 0 || accepted > UINT32_MAX) {
    fprintf(stderr, "%s: invalid accepted-LOR count: %llu\n",
            label, (unsigned long long)accepted);
    free(center_counts);
    free(image);
    free(previous);
    return NULL;
  }

  for (size_t h = 0; h < RES; h++)
    image->values[h] = phantom_mask[h] ? center_counts->counts[h] : 0.0;

  if (!normalize_over_phantom(image)) {
    fprintf(stderr, "%s: failed to normalize initial image.\n", label);
    free(center_counts);
    free(image);
    free(previous);
    return NULL;
  }
  image->background = 1e-6;

  printf("\n%s: total LORs = %llu, accepted = %llu\n",
         label, (unsigned long long)total, (unsigned long long)accepted);

  if (series_file != NULL && !write_image(series_file, image)) {
    fprintf(stderr, "%s: failed to write initial image.\n", label);
    free(center_counts);
    free(image);
    free(previous);
    return NULL;
  }

  thread_data data[THREADS];
  memset(data, 0, sizeof(data));

  for (int t = 0; t < THREADS; t++) {
    data[t].num_lors =
        (uint)(accepted / THREADS +
               ((uint64_t)t < accepted % THREADS ? 1 : 0));
    data[t].data = malloc((size_t)data[t].num_lors * sizeof(comp_lor));
    if (data[t].data == NULL && data[t].num_lors > 0) {
      fprintf(stderr, "%s: allocation failed for thread %d.\n", label, t);
      for (int q = 0; q < t; q++) free(data[q].data);
      free(center_counts);
      free(image);
      free(previous);
      return NULL;
    }
    data[t].current_image = image;
  }

  rewind(lor_file);
  uint64_t n = 0;
  while (read_lor(&current, lor_file)) {
    size_t h;
    if (!point_to_index(current.center, &h)) continue;

    int t = (int)(n % THREADS);
    size_t q = (size_t)(n / THREADS);
    if (q >= data[t].num_lors) {
      fprintf(stderr, "%s: LOR distribution overflow.\n", label);
      for (int z = 0; z < THREADS; z++) free(data[z].data);
      free(center_counts);
      free(image);
      free(previous);
      return NULL;
    }
    data[t].data[q] = get_comp_lor(&current);
    n++;
  }

  if (n != accepted) {
    fprintf(stderr, "%s: accepted count changed between passes.\n", label);
    for (int z = 0; z < THREADS; z++) free(data[z].data);
    free(center_counts);
    free(image);
    free(previous);
    return NULL;
  }

  for (uint iteration = 0; iteration < iterations; iteration++) {
    memcpy(previous->values, image->values, RES * sizeof(double));

    pthread_t threads[THREADS];
    for (int t = 0; t < THREADS; t++) {
      int status = pthread_create(&threads[t], NULL, worker, &data[t]);
      if (status != 0) {
        fprintf(stderr, "%s: pthread_create failed: %s\n",
                label, strerror(status));
        return NULL;
      }
    }

    graph *expectation = calloc(1, sizeof(graph));
    if (expectation == NULL) return NULL;
    double background_sum = 0.0;

    for (int t = 0; t < THREADS; t++) {
      graph *part = NULL;
      int status = pthread_join(threads[t], (void **)&part);
      if (status != 0 || part == NULL) {
        fprintf(stderr, "%s: worker join failed.\n", label);
        free(expectation);
        return NULL;
      }
      graph_add(expectation, part);
      background_sum += part->background;
      free(part);
    }

    graph_mult(image, expectation);
    free(expectation);

    image->background =
        image->background * background_sum / (double)accepted;

    if (!normalize_over_phantom(image)) {
      fprintf(stderr, "%s: normalization failed at iteration %u.\n",
              label, iteration + 1);
      return NULL;
    }

    double diff = 0.0;
    size_t count = 0;
    for (size_t h = 0; h < RES; h++) {
      if (!phantom_mask[h]) continue;
      diff += fabs(image->values[h] - previous->values[h]);
      count++;
    }

    printf("%s | iteration %u/%u | masked MAE: %e | background: %e\n",
           label, iteration + 1, iterations,
           count ? diff / (double)count : 0.0,
           image->background);

    if (series_file != NULL && !write_image(series_file, image)) {
      fprintf(stderr, "%s: failed to write iteration %u.\n",
              label, iteration + 1);
      return NULL;
    }
  }

  for (int t = 0; t < THREADS; t++) free(data[t].data);
  free(center_counts);
  free(previous);
  rewind(lor_file);
  return image;
}

static graph *make_relative_sensitivity(const graph *calibration) {
  graph *s = calloc(1, sizeof(graph));
  if (s == NULL) return NULL;

  size_t floored = 0;
  double min_s = INFINITY;
  double max_s = 0.0;
  double sum = 0.0;
  size_t count = 0;

  for (size_t h = 0; h < RES; h++) {
    if (!phantom_mask[h]) continue;
    double value = calibration->values[h];
    if (!isfinite(value) || value < MIN_RELATIVE_SENSITIVITY) {
      value = MIN_RELATIVE_SENSITIVITY;
      floored++;
    }
    s->values[h] = value;
    if (value < min_s) min_s = value;
    if (value > max_s) max_s = value;
    sum += value;
    count++;
  }

  printf("\nRelative sensitivity map:\n");
  printf("  mean: %.12g\n", count ? sum / (double)count : 0.0);
  printf("  min:  %.12g\n", min_s);
  printf("  max:  %.12g\n", max_s);
  printf("  voxels floored to %.6f: %zu\n\n",
         MIN_RELATIVE_SENSITIVITY, floored);
  return s;
}

static graph *post_correct(const graph *nema, const graph *sensitivity) {
  graph *out = calloc(1, sizeof(graph));
  if (out == NULL) return NULL;

  for (size_t h = 0; h < RES; h++) {
    if (phantom_mask[h])
      out->values[h] = nema->values[h] / sensitivity->values[h];
  }
  out->background = nema->background;

  if (!normalize_over_phantom(out)) {
    free(out);
    return NULL;
  }
  return out;
}

static void print_usage(const char *program) {
  printf("Usage:\n");
  printf("  %s image.lor uniform_calibration.lor output_directory iterations\n\n",
         program);
  printf("Example:\n");
  printf("  %s data/HGMTNEMAIQ.lor data/HGMTSensCal.lor data/ 10\n",
         program);
}

int main(int argc, char **argv) {
  char **flags = get_flags(argc, argv);
  char **args = get_args(argc, argv);

  for (int i = 0; i < num_flags(argc, argv); i++) {
    if (strcmp(flags[i], "-h") == 0 || strcmp(flags[i], "--help") == 0) {
      print_usage(argv[0]);
      return EXIT_SUCCESS;
    }
  }

  if (num_args(argc, argv) != 4) {
    print_usage(argv[0]);
    return EXIT_FAILURE;
  }

  char *end = NULL;
  unsigned long parsed = strtoul(args[3], &end, 10);
  if (end == args[3] || *end != '\0') {
    fprintf(stderr, "Invalid iteration count: %s\n", args[3]);
    return EXIT_FAILURE;
  }
  uint iterations = (uint)parsed;

  FILE *image_lor = fopen(args[0], "rb");
  FILE *cal_lor = fopen(args[1], "rb");
  if (image_lor == NULL || cal_lor == NULL) {
    fprintf(stderr, "Could not open one or both LOR files: %s\n",
            strerror(errno));
    if (image_lor) fclose(image_lor);
    if (cal_lor) fclose(cal_lor);
    return EXIT_FAILURE;
  }

  printf("Grid: %d x %d x %d\n", X_RES, Y_RES, Z_RES);
  printf("Extent: %.3f x %.3f x %.3f cm\n",
         X_LENGTH, Y_LENGTH, Z_LENGTH);

  for (int i = 0; i < EXP_LOOKUP_RES; i++) {
    double x = min_exponent -
               i * min_exponent / (EXP_LOOKUP_RES - 1);
    exp_lookup[i] = exp(x);
  }
  build_phantom_mask();

  char *cal_name = NULL;
  char *image_name = NULL;
  char *sens_name = NULL;
  char *corrected_name = NULL;

  if (asprintf(&cal_name, "%scalibration_em.voxels", args[2]) < 0 ||
      asprintf(&image_name, "%simage_em.voxels", args[2]) < 0 ||
      asprintf(&sens_name, "%srelative_sensitivity.voxels", args[2]) < 0 ||
      asprintf(&corrected_name, "%simage_em_post_corrected.voxels", args[2]) < 0) {
    fprintf(stderr, "Could not allocate output filenames.\n");
    return EXIT_FAILURE;
  }

  FILE *cal_series = fopen(cal_name, "wb");
  FILE *image_series = fopen(image_name, "wb");
  if (cal_series == NULL || image_series == NULL) {
    fprintf(stderr, "Could not open reconstruction output files.\n");
    return EXIT_FAILURE;
  }

  if (!write_header(cal_series, iterations + 1) ||
      !write_header(image_series, iterations + 1)) {
    fprintf(stderr, "Could not write reconstruction headers.\n");
    return EXIT_FAILURE;
  }

  graph *calibration =
      reconstruct(cal_lor, iterations, cal_series, "CALIBRATION");
  fclose(cal_series);
  if (calibration == NULL) return EXIT_FAILURE;

  graph *nema =
      reconstruct(image_lor, iterations, image_series, "NEMA");
  fclose(image_series);
  if (nema == NULL) return EXIT_FAILURE;

  graph *sensitivity = make_relative_sensitivity(calibration);
  graph *corrected = sensitivity ? post_correct(nema, sensitivity) : NULL;
  if (sensitivity == NULL || corrected == NULL) {
    fprintf(stderr, "Could not construct post-corrected image.\n");
    return EXIT_FAILURE;
  }

  FILE *sens_file = fopen(sens_name, "wb");
  FILE *corrected_file = fopen(corrected_name, "wb");
  if (sens_file == NULL || corrected_file == NULL) {
    fprintf(stderr, "Could not open final output files.\n");
    return EXIT_FAILURE;
  }

  bool ok = write_header(sens_file, 1) &&
            write_image(sens_file, sensitivity) &&
            write_header(corrected_file, 1) &&
            write_image(corrected_file, corrected);

  fclose(sens_file);
  fclose(corrected_file);

  if (!ok) {
    fprintf(stderr, "Could not write final output images.\n");
    return EXIT_FAILURE;
  }

  printf("\nFinished.\n");
  printf("Calibration EM series: %s\n", cal_name);
  printf("NEMA EM series: %s\n", image_name);
  printf("Relative sensitivity: %s\n", sens_name);
  printf("Post-corrected image: %s\n", corrected_name);

  free(calibration);
  free(nema);
  free(sensitivity);
  free(corrected);
  free(cal_name);
  free(image_name);
  free(sens_name);
  free(corrected_name);
  fclose(image_lor);
  fclose(cal_lor);
  return EXIT_SUCCESS;
}*/