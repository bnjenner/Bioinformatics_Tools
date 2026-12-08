/////////////////////////////////////////////////////////////////
/*
	cuda_PCA

	Input: features (e.g. genes) as rows, samples as columns.
	Each feature is mean-centered across samples, then the centered matrix X (m x n)
	is factored with an SVD, X = U S V^T. The PC scores for the samples are
	X^T U = V S, so they come straight from V and S: U is never formed, which keeps
	memory at roughly one copy of the data (it used to be several m x m matrices).
	PC signs are arbitrary (any PC may come out negated).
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
#include <getopt.h>

/////////////////////////////////////////////////////////////////
void display_help(const char* program) {
   std::cerr << "Description: cuda_PCA is a tool for Principal Component Analysis utilizing GPU computing\n"
             << "             through CUDA and its libraries. Input has features (e.g. genes) as rows\n"
             << "             and samples as columns. Current calculations are not batched, so the\n"
             << "             data matrix must fit in GPU memory. Resulting PC matrix (samples x PCs)\n"
             << "             is printed to standard out.\n\n"
             << "Usage: " << program << " [ -h help ] filename > output.txt\n\n"
             << "Options:\n"
             << "  -h                Displays help message\n"
             << std::endl;
}

void argparse(int argc, char** argv, std::string &filename) {
   int opt;

   while ((opt = getopt(argc, argv, "h")) != -1) {
      switch (opt) {
         case 'h':
            display_help(argv[0]);
            exit(EXIT_SUCCESS);
         default:
            display_help(argv[0]);
            exit(EXIT_FAILURE);
      }
   }

   if (optind >= argc) {
      display_help(argv[0]);
      exit(EXIT_FAILURE);
   }

   filename = argv[optind];
}


/////////////////////////////////////////////////////////////////
int main(int argc, char* argv[]) {

   // Arguments
   std::string filename;
   argparse(argc, argv, filename);

   std::cerr << "// cuda_PCA\n";
   /////////////////////////////////////////////////////////////////
   // Read in TSV
   std::cerr << "// Parsing file..........................";
   TSV<float> table(filename);
   table.read_delim('\t');

   const int m = table.rows;   // features (rows of the file)
   const int n = table.cols;   // samples (columns of the file)
   const int k = std::min(m, n);   // number of PCs
   const std::vector<std::string> sample_names = table.col_names;
   if (n < 2) { std::cerr << "\n// ERROR: need at least 2 samples (columns).\n"; exit(EXIT_FAILURE); }

   // Managed memory: the table is flattened straight into memory the GPU can use,
   // so no separate host copy and host-to-device transfer are needed.
   float *d_mat;
   cuda_assert(cudaMallocManaged((void**)&d_mat, (size_t)m * n * sizeof(float)));
   table.flatten_into(d_mat);     // column major, m x n
   table.clear_data();            // drop the parsed copy
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   // Create handles
   cublasHandle_t handle;
   cublas_assert(cublasCreate(&handle), "could not create cuBLAS handle");
   cusolverDnHandle_t cusolver_handle;
   cusolver_assert(cusolverDnCreate(&cusolver_handle), "could not create cuSOLVER handle");

   /////////////////////////////////////////////////////////////////
   // Mean-Center Data: mu = X * (1/n) * ones;  X = X - mu * ones^T
   std::cerr << "// Mean Centering Matrix.................";
   float *d_ones = device_fill(n, 1.0f);
   float *d_mu;
   cuda_assert(cudaMalloc((void**)&d_mu, m * sizeof(float)));

   float alpha = 1.0f / n;
   float beta = 0.0f;
   cublas_assert(cublasSgemv(handle, CUBLAS_OP_N, m, n,
                             &alpha, d_mat, m,
                             d_ones, 1, &beta,
                             d_mu, 1), "could not compute feature means");
   alpha = -1.0f;
   cublas_assert(cublasSger(handle, m, n,
                            &alpha, d_mu, 1,
                            d_ones, 1,
                            d_mat, m), "could not center matrix");
   cuda_assert(cudaFree(d_mu));
   cuda_assert(cudaFree(d_ones));
   std::cerr << "COMPLETE\n";

   //////////////////////////////////////////////////////////////////
   // Singular Value Decomposition
   //
   // cuSOLVER's gesvd needs rows >= cols.
   //   tall (m >= n): SVD of X,   X   = U S V^T  -> scores = V S   (need V^T only)
   //   wide (m <  n): SVD of X^T, X^T = V S U^T  -> scores = V S   (need its left vectors only)
   std::cerr << "// Performing SVD........................";
   const bool tall = (m >= n);
   float *d_A = d_mat;
   int a_rows = m, a_cols = n;

   if (!tall) {
      // d_A = X^T (n x m)
      cuda_assert(cudaMalloc((void**)&d_A, (size_t)n * m * sizeof(float)));
      cuda_assert(cudaMemset(d_A, 0, (size_t)n * m * sizeof(float)));   // B operand below (beta = 0)
      alpha = 1.0f; beta = 0.0f;
      cublas_assert(cublasSgeam(handle, CUBLAS_OP_T, CUBLAS_OP_N,
                                n, m,
                                &alpha, d_mat, m,
                                &beta, d_A, n,
                                d_A, n), "could not transpose matrix");
      cuda_assert(cudaDeviceSynchronize());
      cuda_assert(cudaFree(d_mat));
      d_mat = nullptr;
      a_rows = n; a_cols = m;
   }

   float *d_S, *d_V, *d_work;
   int *d_info;
   int lwork = 0;
   cuda_assert(cudaMalloc((void**)&d_S, k * sizeof(float)));
   cuda_assert(cudaMalloc((void**)&d_V, (size_t)n * k * sizeof(float)));  // V^T (tall) or V (wide)
   cuda_assert(cudaMalloc((void**)&d_info, sizeof(int)));
   cusolver_assert(cusolverDnSgesvd_bufferSize(cusolver_handle, a_rows, a_cols, &lwork),
                   "could not size SVD workspace");
   cuda_assert(cudaMalloc((void**)&d_work, (size_t)lwork * sizeof(float)));

   if (tall) {
      // jobu = 'N': U is never formed. jobvt = 'S': V^T is k x n (k == n here).
      cusolver_assert(cusolverDnSgesvd(cusolver_handle, 'N', 'S',
                                       a_rows, a_cols, d_A, a_rows,
                                       d_S,
                                       nullptr, a_rows,      // U (not computed)
                                       d_V, k,               // V^T
                                       d_work, lwork, nullptr, d_info),
                      "could not perform SVD");
   } else {
      // jobu = 'S': left vectors of X^T (= V) are n x k. jobvt = 'N'.
      cusolver_assert(cusolverDnSgesvd(cusolver_handle, 'S', 'N',
                                       a_rows, a_cols, d_A, a_rows,
                                       d_S,
                                       d_V, a_rows,          // V
                                       nullptr, a_cols,      // (not computed)
                                       d_work, lwork, nullptr, d_info),
                      "could not perform SVD");
   }
   const int info = get_dev_info(d_info);
   if (info != 0) {
      std::cerr << "FAILED\n// ERROR: SVD did not converge (devInfo = " << info << ").\n";
      exit(EXIT_FAILURE);
   }
   cuda_assert(cudaFree(d_work));
   cuda_assert(cudaFree(d_A));
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   // PC scores = V * diag(S)   (samples x PCs)
   std::cerr << "// Computing PC Scores...................";
   float *d_scores;
   cuda_assert(cudaMalloc((void**)&d_scores, (size_t)n * k * sizeof(float)));
   cuda_assert(cudaMemset(d_scores, 0, (size_t)n * k * sizeof(float)));   // B operand of geam (beta = 0)

   if (tall) {
      // V = (V^T)^T, written into d_scores, then scaled in place
      alpha = 1.0f; beta = 0.0f;
      cublas_assert(cublasSgeam(handle, CUBLAS_OP_T, CUBLAS_OP_N,
                                n, k,
                                &alpha, d_V, k,
                                &beta, d_scores, n,
                                d_scores, n), "could not transpose V^T");
      cublas_assert(cublasSdgmm(handle, CUBLAS_SIDE_RIGHT, n, k,
                                d_scores, n, d_S, 1,
                                d_scores, n), "could not scale scores");
   } else {
      cublas_assert(cublasSdgmm(handle, CUBLAS_SIDE_RIGHT, n, k,
                                d_V, n, d_S, 1,
                                d_scores, n), "could not scale scores");
   }

   std::vector<float> scores((size_t)n * k);
   cuda_assert(cudaMemcpy(scores.data(), d_scores, scores.size() * sizeof(float), cudaMemcpyDeviceToHost));
   std::cerr << "COMPLETE\n";

   /////////////////////////////////////////////////////////////////
   // Report results
   output_pca(scores.data(), n, k, sample_names);

   ///////////////////////////////////////////////////////////////
   // Free up memory
   cudaFree(d_scores);
   cudaFree(d_V);
   cudaFree(d_S);
   cudaFree(d_info);
   cusolverDnDestroy(cusolver_handle);
   cublasDestroy(handle);
   cudaDeviceReset();

   std::cerr << "// PROGRAM COMPLETED SUCCESSFULLY!\n";
   return 0;
}
