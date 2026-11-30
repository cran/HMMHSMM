// [[Rcpp::depends(Rcpp)]]
#define RCPP_NO_RTTI
#define RCPP_NO_SUGAR
#include <Rcpp.h>
#include <vector>
#include <cassert>

using namespace Rcpp;

inline int minValue(int a, int b) { return (a < b) ? a : b; }

// Matrix access of contiguously allocated arrays
#define ALPHA(j, t) alpha[(j) * totalLen + (t)]
#define BETA(j, t) beta[(j) * totalLen + (t)]
#define STATEIN(j, t) statein[(j) * totalLen + (t)]
#define ZETA(j, t) zeta[(j) * totalLen + (t)]
#define TRANSMATRIX(i, j) transMatrix[(i) * numStates + (j)]


// [[Rcpp::export]]
List backwards(NumericMatrix transProb, NumericVector initDist, NumericMatrix obsProb,
               NumericMatrix durProb, NumericMatrix survProb, IntegerVector seqLen,
               int numStates, IntegerVector maxDur, NumericMatrix backwardProb,
               NumericVector normConst, NumericVector eta, NumericVector forwardVars,
               NumericVector stateProb, NumericVector xi,
               int totalLen, NumericVector backwardVars) {

  const int currLen = seqLen[0];

  double* trans = &transProb[0];
  double* obs   = &obsProb[0];
  double* dur   = &durProb[0];
  double* surv  = &survProb[0];
  double* back  = &backwardProb[0];
  double* norm  = &normConst[0];

  /* ===== Allocation ===== */

  std::vector<double> alpha(numStates * totalLen, 0.0);
  std::vector<double> beta(numStates * totalLen, 0.0);
  std::vector<double> statein(numStates * totalLen, 0.0);
  std::vector<double> zeta(numStates * totalLen, 0.0);
  std::vector<double> transMatrix(numStates * numStates, 0.0);


  std::vector<double> sumProb(numStates, 0.0);

  /* ===== Forward recursion ===== */

  for (int t = 0; t < currLen; t++) {
    norm[t] = 0.0;

    for (int j = 0; j < numStates; j++) {
      double currProb = obs[j*totalLen + t];

      const int jmaxDur = j * maxDur[j];

      if (t < currLen - 1) {
        for (int u = 1; u <= minValue(t + 1, maxDur[j]); u++) {
          if (u < t + 1) {
            // alpha is initialized to zero
            ALPHA(j, t) += currProb * dur[jmaxDur + u - 1]
                            * BETA(j, t - u + 1);

            norm[t] += currProb * surv[jmaxDur + u - 1]
                     * BETA(j, t - u + 1);

            double denom = norm[t - u] > 1e-300 ? norm[t - u] : 1e-300;
            currProb *= obs[j*totalLen + t - u] / denom;
          } else {
            double survivor = (u == 1) ? 1.0 : surv[jmaxDur + u - 2];
            ALPHA(j, t) += currProb * survivor * initDist[j];
            norm[t]        += currProb * survivor * initDist[j];
          }
        }
      } else {
        for (int u = 1; u <= minValue(t + 1, maxDur[j]); u++) {
          if (u < currLen) {
            ALPHA(j, t) += currProb * surv[jmaxDur + u - 1]
                            * BETA(j, currLen - u);

            double denom = norm[currLen - 1 - u] > 1e-300
                         ? norm[currLen - 1 - u] : 1e-300;
            currProb *= obs[j*totalLen + currLen - 1 - u] / denom;
          } else {
            double survivor = (currLen == 1) ? 1.0
                                             : surv[jmaxDur + currLen - 2];
            ALPHA(j, t) += currProb * survivor * initDist[j];
          }
        }
        norm[t] += ALPHA(j, t);
      }
    }

    double denom = norm[t] > 1e-300 ? norm[t] : 1e-300;
    for (int j = 0; j < numStates; j++)
      ALPHA(j, t) = ALPHA(j, t) / denom + 1e-300;

    if (t < currLen - 1) {
      for (int j = 0; j < numStates; j++) {
        BETA(j, t + 1) = 0.0;
        for (int i = 0; i < numStates; i++)
          BETA(j, t + 1) += trans[j * numStates + i] * ALPHA(i, t);
      }
    }
  }

  /* ===== Backward recursion ===== */

  for (int j = 0; j < numStates; j++) {
    ZETA(j, currLen - 1) = ALPHA(j, currLen - 1);
  }

  for (int j = 0; j < numStates; j++)
    for (int u = 1; u < maxDur[j]; u++)
      eta[j * maxDur[j] + u - 1] = 0.0;

  for (int t = currLen - 2; t >= 0; t--) {
    for (int j = 0; j < numStates; j++) {
      STATEIN(j, t + 1) = 0.0;
      double currProb = 1.0;

      for (int u = 1; u <= minValue(currLen - 1 - t, maxDur[j]); u++) {
        double denom = norm[t + u] > 1e-300 ? norm[t + u] : 1e-300;
        currProb *= obs[j*totalLen + t + u] / denom;

        if (u < currLen - 1 - t) {
          double tmp = back[j*totalLen + t + u] / ALPHA(j, t + u) * currProb;
          STATEIN(j, t + 1) += tmp * dur[j * maxDur[j] + u - 1];
          eta[j * maxDur[j] + u - 1] += tmp * dur[j * maxDur[j] + u - 1]
                                      * BETA(j, t + 1);
        } else {
          STATEIN(j, t + 1) += currProb * surv[j * maxDur[j] + u - 1];
          eta[j * maxDur[j] + u - 1] += currProb * dur[j * maxDur[j] + u - 1]
                                      * BETA(j, t + 1);
        }

        if (t == 0) {
          double survivor = (u == 1) ? 1.0 : surv[j * maxDur[j] + u - 2];
          eta[j * maxDur[j] + u - 1] += currProb * survivor * initDist[j];
        }
      }
    }

    for (int j = 0; j < numStates; j++) {
      back[j*totalLen + t] = 0.0;
      for (int k = 0; k < numStates; k++)
        back[j*totalLen + t] += STATEIN(k, t + 1) * trans[k * numStates + j];
      back[j*totalLen + t] *= ALPHA(j, t);
      ZETA(j, t) = back[j*totalLen + t]
                    + ZETA(j, t + 1)
                    - STATEIN(j, t + 1) * BETA(j, t + 1);
    }
  }

  /* ===== Parameter updates ===== */

  for (int i = 0; i < numStates; i++) {
    initDist[i] = ZETA(i, 0);
    for (int t = 0; t < currLen - 2; t++)
      sumProb[i] += back[i*totalLen + t];

    for (int j = 0; j < numStates; j++)
      for (int t = 0; t < currLen - 2; t++)
        // Initialized to zero
        TRANSMATRIX(i, j) += STATEIN(j, t + 1)
                           * trans[j * numStates + i]
                           * ALPHA(i, t);
  }

  for (int i = 0; i < numStates; i++)
    for (int j = 0; j < numStates; j++)
      trans[j * numStates + i] = TRANSMATRIX(i, j) / sumProb[i];

  for (int j = 0; j < numStates; j++)
    for (int t = 0; t < totalLen; t++) {
      xi[j * totalLen + t]           = ZETA(j, t);
      forwardVars[j * totalLen + t]  = ALPHA(j, t);
      backwardVars[j * totalLen + t] = STATEIN(j, t);
    }

  return List::create(
    Named("xi")           = xi,
    Named("forwardVars")  = forwardVars,
    Named("backwardVars") = backwardVars,
    Named("init")         = initDist,
    Named("transProb")    = transProb,
    Named("eta")          = eta,
    Named("normConst")    = normConst
  );
}

#undef ALPHA
#undef BETA
#undef STATEIN
#undef ZETA
#undef TRANSMATRIX
