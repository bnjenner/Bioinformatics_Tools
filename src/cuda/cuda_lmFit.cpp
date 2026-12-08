/////////////////////////////////////////////////////////////////
/*
	cuda_lmFit

	Fits Y = X b for every gene by (weighted) least squares:
	    b = (X^T W X)^-1 X^T W y      for each gene's expression vector y

	Inputs:
	    X_file        design matrix, samples as rows, coefficients as columns  (m x p)
	    Y_file        expression, genes as rows, samples as columns            (g x m)
	    weights_file  optional, samples as rows, one column of weights >= 0    (m x 1)
	Sample names must match, in the same order, across all files.

	All genes are solved at once: X^T W X (p x p) is Cholesky-factored a single time
	and applied to the p x g right-hand side X^T W Y^T. No explicit inverse is formed.
*/
/////////////////////////////////////////////////////////////////

// cuBLAS and cuSolver
#include "cublas_v2.h"
#include "cusolverDn.h"

// utils
#include "tsv.h"
#include "cuda_utils.h"

// STL
#include <iostream>
#include <cmath>
#include <getopt.h>

/////////////////////////////////////////////////////////////////
void display_help(const char* program) {
   std::cerr << "Description: cuda_lmFit is a tool for fitting linear models utilizing GPU computing.\n"
             << "             Currently implements the (standard or weighted) least squares\n"
             << "             algorithm, fitting every gene (row) of Y_file against the design\n"
             << "             matrix. Does not filter or perform normalization. Uses formula\n"
             << "             Y = Xb. Coefficients (genes x coefficients) are printed to standard out.\n\n"
             << "Usage: " << program << " [ OPTIONS ] Y_file X_file \n\n"
             << "  Y_file            Expression table: genes as rows, samples as columns.\n"
             << "  X_file            Design matrix: samples as rows, coefficients as columns.\n\n"
             << "Options:\n"
             << "  -h                Displays help message.\n"
             << "  -w weights_file   File containing per-sample weights. If not specified, least squares is unweighted."
             << std::endl;
}


void argparse(int argc, char** argv, std::string &y_filename, std::string &x_filename, std::string &weights_file) {

   int opt;

   while ((opt = getopt(argc, argv, "w:h")) != -1) {
      switch (opt) {
         case 'w':
            weights_file = optarg;
            break;
         case 'h':
            display_help(argv[0]);
            exit(EXIT_SUCCESS);
         default:
            display_help(argv[0]);
            exit(EXIT_FAILURE);
      }
   }

   if (argc - optind != 2) {
      display_help(argv[0]);
      std::cerr << "// ERROR: expected exactly two files: Y_file X_file.\n";
      exit(EXIT_FAILURE);
   }

   y_filename = argv[optind];
   x_filename = argv[optind + 1];
}


// Exit unless two sample-name lists are identical (same names, same order)
void check_names(const std::vector<std::string> &a, const std::string &a_desc,
                 const std::vector<std::string> &b, const std::string &b_desc) {
   if (a.size() != b.size()) {
      std::cerr << "\n// ERROR: " << a_desc << " has " << a.size() << " samples but "
                << b_desc << " has " << b.size() << ".\n";
      exit(EXIT_FAILURE);
   }
   for (size_t i = 0; i < a.size(); i++) {
      if (a[i] != b[i]) {
         std::cerr << "\n// ERROR: sample " << i + 1 << " is '" << a[i] << "' in " << a_desc
                   << " but '" << b[i] << "' in " << b_desc
                   << ". Sample names must match, in the same order.\n";
         exit(EXIT_FAILURE);
      }
   }
}


/////////////////////////////////////////////////////////////////
int main(int argc, char* argv[]) {

   std::string y_filename;
   std::string x_filename;
   std::string weights_file;

   argparse(argc, argv, y_filename, x_filename, weights_file);

   std::cerr << "// cuda_lmFit\n";

   /////////////////////////////////////////////////////////////////
   // Read in files
   std::cerr << "// Parsing files....................";
   TSV<float> x_table(x_filename);
   x_table.read_delim('\t');
   TSV<float> y_table(y_filename);
   y_table.read_delim('\t');

   const int m = x_table.rows;   // samples
   const int p = x_table.cols;   // coefficients
   const int g = y_table.rows;   // genes
   check_names(x_table.row_names, "X_file rows", y_table.col_names, "Y_file columns");
   if (m <= p) {
      std::cerr << "\n// ERROR: need more samples (" << m << ") than coefficients (" << p << ").\n";
      exit(EXIT_FAILURE);
   }

   std::vector<float> weights(m, 1.0f);
   if (!weights_file.empty()) {
      TSV<float> w_table(weights_file);
      w_table.read_delim('\t');
      if (w_table.cols != 1) {
         std::cerr << "\n// ERROR: weights file must have exactly one column of weights.\n";
         exit(EXIT_FAILURE);
      }
      check_names(x_table.row_names, "X_file rows", w_table.row_names, "weights file rows");
      for (int i = 0; i < m; i++) {
         weights[i] = w_table.data[i][0];
         if (!std::isfinite(weights[i]) || weights[i] < 0) {
            std::cerr << "\n// ERROR: weight for sample '" << w_table.row_names[i]
                      << "' must be finite and >= 0.\n";
            exit(EXIT_FAILURE);
         }
      }
   }

   // Device copies. Y can be large: managed memory avoids keeping a separate host copy
   // alongside the device copy.
   float *d_X, *d_Y, *d_w;
   cuda_assert(cudaMallocManaged((void**)&d_X, (size_t)m * p * sizeof(float)));
   cuda_assert(cudaMallocManaged((void**)&d_Y, (size_t)g * m * sizeof(float)));
   x_table.flatten_into(d_X);    // m x p, column major
   y_table.flatten_into(d_Y);    // g x m, column major
   x_table.clear_data();
   y_table.clear_data();
   cuda_assert(cudaMalloc((void**)&d_w, m * sizeof(float)));
   cuda_assert(cudaMemcpy(d_w, weights.data(), m * sizeof(float), cudaMemcpyHostToDevice));
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   // Create handles
   cublasHandle_t handle;
   cublas_assert(cublasCreate(&handle), "could not create cuBLAS handle");
   cusolverDnHandle_t cusolver_handle;
   cusolver_assert(cusolverDnCreate(&cusolver_handle), "could not create cuSOLVER handle");

   float *d_WX, *d_XtWX, *d_B;
   cuda_assert(cudaMalloc((void**)&d_WX, (size_t)m * p * sizeof(float)));    // W X        (m x p)
   cuda_assert(cudaMalloc((void**)&d_XtWX, (size_t)p * p * sizeof(float)));  // X^T W X    (p x p)
   cuda_assert(cudaMalloc((void**)&d_B, (size_t)p * g * sizeof(float)));     // X^T W Y^T, then coefficients (p x g)

   /////////////////////////////////////////////////////////////////
   std::cerr << "// Weighting Design Matrix..........";
   cublas_assert(cublasSdgmm(handle, CUBLAS_SIDE_LEFT, m, p,
                             d_X, m, d_w, 1,
                             d_WX, m), "could not weight design matrix");
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   std::cerr << "// Calculating X^t * W * X..........";
   float alpha = 1.0f;
   float beta = 0.0f;
   cublas_assert(cublasSgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N,
                             p, p, m,
                             &alpha, d_X, m,
                             d_WX, m, &beta,
                             d_XtWX, p), "could not calculate X^T W X");
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   std::cerr << "// Calculating X^t * W * Y^t........";
   // (W X)^T (p x m)  *  Y^T (m x g)  ->  p x g
   cublas_assert(cublasSgemm(handle, CUBLAS_OP_T, CUBLAS_OP_T,
                             p, g, m,
                             &alpha, d_WX, m,
                             d_Y, g, &beta,
                             d_B, p), "could not calculate X^T W Y^T");
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   // Solve (X^T W X) B = X^T W Y^T by Cholesky (X^T W X is symmetric positive definite
   // when the design has full column rank). Faster and more accurate than an inverse.
   std::cerr << "// Solving for Coefficients.........";
   float *d_work;
   int *d_info;
   int lwork = 0;
   cuda_assert(cudaMalloc((void**)&d_info, sizeof(int)));
   cusolver_assert(cusolverDnSpotrf_bufferSize(cusolver_handle, CUBLAS_FILL_MODE_LOWER,
                                               p, d_XtWX, p, &lwork),
                   "could not size Cholesky workspace");
   cuda_assert(cudaMalloc((void**)&d_work, (size_t)lwork * sizeof(float)));

   cusolver_assert(cusolverDnSpotrf(cusolver_handle, CUBLAS_FILL_MODE_LOWER,
                                    p, d_XtWX, p,
                                    d_work, lwork, d_info),
                   "could not factor X^T W X");
   int info = get_dev_info(d_info);
   if (info != 0) {
      std::cerr << "FAILED\n// ERROR: X^T W X is not positive definite (devInfo = " << info << ").\n"
                << "//        The design matrix is likely rank deficient (collinear columns),\n"
                << "//        or too many weights are zero.\n";
      exit(EXIT_FAILURE);
   }

   cusolver_assert(cusolverDnSpotrs(cusolver_handle, CUBLAS_FILL_MODE_LOWER,
                                    p, g, d_XtWX, p,
                                    d_B, p, d_info),
                   "could not solve for coefficients");
   info = get_dev_info(d_info);
   if (info != 0) {
      std::cerr << "FAILED\n// ERROR: Cholesky solve failed (devInfo = " << info << ").\n";
      exit(EXIT_FAILURE);
   }
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   // Report results
   std::vector<float> coefs((size_t)p * g);
   cuda_assert(cudaMemcpy(coefs.data(), d_B, coefs.size() * sizeof(float), cudaMemcpyDeviceToHost));
   output_fit(coefs.data(), p, g, y_table.row_names, x_table.col_names);

   //////////////////////////////////////////////////////////////////////////////////
   // Free up memory
   cudaFree(d_work);
   cudaFree(d_info);
   cudaFree(d_B);
   cudaFree(d_XtWX);
   cudaFree(d_WX);
   cudaFree(d_w);
   cudaFree(d_Y);
   cudaFree(d_X);
   cusolverDnDestroy(cusolver_handle);
   cublasDestroy(handle);
   cudaDeviceReset();

   std::cerr << "// PROGRAM COMPLETED SUCCESSFULLY!\n";
   return 0;
}
