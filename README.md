# Bioinformatics Tools

A collection of commandline tools for common bioinformatics tasks written in C++ because this is the least inconvient way for me to do this sometimes.

## Tools

### FASTQ/FASTA
* **revcomp**:        Reverse Complements sequences from FASTQ/FASTA files<br>
* **transcribe**:     Transcribes sequences from FASTQ/FASTA files<br>
* **translate**:      Translates sequences from FASTQ/FASTA files<br>

### FASTQ
* **fastqtofasta**:   Converts FASTQ files to FASTA<br>
* **qdist**:          Calculates PHRED score distribution from FASTQ<br>
* **qbycycle**        Calculates average PHRED score by position from FASTQ<br>

### FASTA
* **flatfasta**:      Flattens multiline fasta files<br>
* **nw_align**:       Needleman Wunsch Global Alignment<br>
* **sw_align**:       Smith Waterman Local Alignment<br>

### BAM
* **bamtofastq**:     Converts BAM files to FASTQ<br>

### GTF
* **gtfget**:         Get GTF Features by Coordinates (chr:start-stop)<br>

### GPU (CUDA)
Built only when a CUDA compiler (`nvcc`) is found at configure time; otherwise they're skipped.
* **cuda_PCA**:       Principal Component Analysis (features as rows, samples as columns)<br>
* **cuda_lmFit**:     (Weighted) least squares linear model fit for every gene<br>

Requires the CUDA toolkit (`nvcc`, cuBLAS, cuSOLVER). Calculations use single precision.
Example inputs are in `test/cuda/`.

## Building
```
cmake -S . -B build
cmake --build build -j
```
Binaries are written to `build/bin/`. Requires CMake 3.18 or newer.

GPU tool options:
* `-DBUILD_CUDA_TOOLS=OFF`: skip the GPU tools even if CUDA is available
* `-DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc`: use a specific `nvcc` (or set `CUDACXX`), e.g. when it isn't on `PATH`
