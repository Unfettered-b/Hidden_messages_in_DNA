library(Rcpp)

cppFunction("
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
IntegerVector kmp_lsp(std::string s){
    int n = s.size();
    IntegerVector lsp(n);
    int j = 0;

    for(int i = 1; i < n; i++){
        while(j > 0 && s[i] != s[j]){
            j = lsp[j - 1];
        }
        if(s[i] == s[j]){
            j++;
        }
        lsp[i] = j;
    }
    return lsp;
}
")

find_repeated_motif <- function(seq, k = NULL) {
    n <- nchar(seq)
    cat("Sequence length:", n, "\n")
    motifs <- list()

    for (start in 1:n) {
        cat("Processing suffix", start, "of", n, "\n")
        suffix <- substr(seq, start, n)

        lsp <- kmp_lsp(suffix)

        k <- lsp[nchar(suffix)] # fixed

        while (k > 0) {
            motifs[[length(motifs) + 1]] <- substr(suffix, 1, k)
            k <- lsp[k]
        }
    } 
    table(unlist(motifs))
}


# Read and collapse the file into a single string
seq <- readLines("D:\\CFolders\\Documents\\Bioinformatics - UCSD\\Vibrio_cholerae.txt")
seq <- paste(seq, collapse = "")

find_repeated_motif(seq)
