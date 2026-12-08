// Basic helper functions
#pragma once

#include <iomanip>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

#include "cuda_runtime.h"
#include "cublas_v2.h"
#include "cusolverDn.h"

// CUDA Error Handling
inline void cuda_assert(cudaError_t status) {
   if (status != cudaSuccess) {
      std::cerr << "\n// CUDA_ERROR: "
                << cudaGetErrorString(status)
                << ".\n";
      exit(EXIT_FAILURE);
   }
}

inline void cublas_assert(cublasStatus_t status, const char *what) {
   if (status != CUBLAS_STATUS_SUCCESS) {
      std::cerr << "\n// CUBLAS_ERROR (" << status << "): " << what << "\n";
      exit(EXIT_FAILURE);
   }
}

inline void cusolver_assert(cusolverStatus_t status, const char *what) {
   if (status != CUSOLVER_STATUS_SUCCESS) {
      std::cerr << "\n// CUSOLVER_ERROR (" << status << "): " << what << "\n";
      exit(EXIT_FAILURE);
   }
}

// Read back a cuSOLVER devInfo value (cudaMemcpy also waits for the GPU to finish)
inline int get_dev_info(const int *d_info) {
   int info = 0;
   cuda_assert(cudaMemcpy(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost));
   return info;
}

// Device vector filled with a constant
inline float* device_fill(const size_t n, const float value) {
   std::vector<float> host(n, value);
   float *d_vec;
   cuda_assert(cudaMalloc((void**)&d_vec, n * sizeof(float)));
   cuda_assert(cudaMemcpy(d_vec, host.data(), n * sizeof(float), cudaMemcpyHostToDevice));
   return d_vec;
}

// Print lmFit Output: coefficients are a (coefs x genes) column-major matrix,
//    printed as one line per gene
inline void output_fit(const float *coefs, const int &num_coefs, const int &num_genes,
                       const std::vector<std::string> &gene_names,
                       const std::vector<std::string> &coef_names) {
   // Print Header
   for (int c = 0; c < num_coefs; c++) { std::cout << coef_names.at(c) << (c + 1 < num_coefs ? "\t" : "\n"); }

   // Print Data
   std::cout << std::setprecision(5);
   for (int g = 0; g < num_genes; g++) {
      std::cout << gene_names.at(g);
      for (int c = 0; c < num_coefs; c++) {
         std::cout << "\t" << coefs[(size_t)g * num_coefs + c];
      }
      std::cout << "\n";
   }
}

// Print PCA Output: scores are a (samples x PCs) column-major matrix
inline void output_pca(const float *mat, const int &rows, const int &cols, const std::vector<std::string> &rownames) {
   // Print Header
   for (int i = 1; i < cols + 1; i++) { std::cout << "PC" << i << (i < cols ? "\t" : "\n"); }

   // Print Data
   std::cout << std::setprecision(5);
   for (int i = 0; i < rows; i++) {
      std::cout << rownames.at(i);
      for (int j = 0; j < cols; j++) {
         std::cout << "\t" << mat[(size_t)j * rows + i];
      }
      std::cout << "\n";
   }
}
