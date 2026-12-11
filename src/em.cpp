#include "mupdog.h"


// [[Rcpp::export]]
void wem_fixp(arma::vec & pivec,
              const arma::mat & lmat,
              arma::mat & etamat,
              const int & nind,
              const int & nclass,
              const arma::vec & weight_vec,
              arma::vec & nvec,
              const long double & lambda) {
  double lsum = 0.0;
  // get eta_jk -----------------
  for (int k = 0; k < nind; k++) {
    lsum = 0.0;
    for (int j = 0; j < nclass; j++) {
      etamat(j, k) = pivec(j) * lmat(j, k);
      lsum = lsum + etamat(j, k);
    }
    for (int j = 0; j < nclass; j++) {
      etamat(j, k) = etamat(j, k) / lsum;
    }
  }
  // get n_j's --------------------------------
  nvec = etamat * weight_vec + lambda;
  // normalize to get pi_j's ------------------
  pivec = nvec / arma::sum(nvec);
}



// [[Rcpp::export]]
double wem_obj(const arma::vec & pivec,
               const arma::vec & weight_vec,
               const arma::mat & lmat,
               const long double & lambda) {
  arma::vec lpi = lmat.t() * pivec;
  double obj = 0.0;
  for (int k = 0; (unsigned)k < weight_vec.n_elem; k++) {
    if ((weight_vec(k) > TOL) && (lpi(k) > TOL)) {
      obj = obj + weight_vec(k) * std::log(lpi(k));
    } else if ((weight_vec(k) > TOL * 1000) && (lpi(k) < TOL)) {
      obj = R_NegInf;
      break;
    } else {
      // do nothing.
    }
  }

  // Add the penalty ----
  double pen = 0.0;
  if (lambda > TOL) {
    pen = lambda * arma::sum(arma::log(pivec));
  }

  return obj + pen;
}


//' EM algorithm to fit weighted ash objective.
//'
//' Solves the following optimization problem
//' \deqn{\max_{\pi} \sum_k w_k \log\left(\sum_j \pi_j \ell_{jk}\right) + \lambda \sum_j \log(\pi_j),}
//' subject to \eqn{\pi_j \geq 0} and \eqn{\sum_j \pi_j = 1}. Equivalently, it maximizes
//' \eqn{\prod_k \left(\sum_j \pi_j \ell_{jk}\right)^{w_k} \prod_j \pi_j^{\lambda}}.
//' When \eqn{\lambda > 0}, this is the posterior mode under a
//' Dirichlet\eqn{(\lambda + 1, \ldots, \lambda + 1)} prior on \eqn{\pi}.
//' It does this using a weighted EM algorithm, accelerated with SQUAREM.
//'
//' @param weight_vec A vector of weights. Each element of \code{weight_vec} corresponds
//'     to a column of \code{lmat}.
//' @param lmat A matrix of inner weights. The columns are the "individuals" and the rows are the "classes."
//' @param pi_init The initial values of \code{pivec}. Each element of \code{pi_init}
//'     corresponds to a row of \code{lmat}. The elements must be non-negative
//'     and are rescaled to sum to one. Classes that start at 0 stay at 0.
//'     Defaults to \code{NULL}, which starts every class at
//'     \code{1 / nrow(lmat)}.
//' @param itermax The maximum number of SQUAREM iterations to take. Each
//'     iteration uses up to three EM updates. Defaults to 1000.
//' @param obj_tol The algorithm stops when the absolute change in the
//'     objective between iterations is less than \code{obj_tol}.
//'     Defaults to \code{10^-6}.
//' @param lambda The non-negative penalty on the pi's. Defaults to 0,
//'     which gives the (unpenalized) maximum likelihood estimate.
//'
//' @return A vector of numerics.
//'
//' @author David Gerard
//'
//' @export
//'
//' @examples
//' set.seed(2)
//' n <- 3
//' p <- 5
//' lmat <- matrix(stats::runif(n * p), nrow = n)
//' weight_vec <- seq_len(p)
//' pi_init <- stats::runif(n)
//' pi_init <- pi_init / sum(pi_init)
//' wem(weight_vec = weight_vec,
//'     lmat       = lmat,
//'     pi_init    = pi_init,
//'     lambda     = 0,
//'     itermax    = 100,
//'     obj_tol    = 10^-6)
//'
//' ## Using the defaults
//' wem(weight_vec = weight_vec, lmat = lmat)
//'
// [[Rcpp::export]]
arma::vec wem(arma::vec weight_vec,
              arma::mat lmat,
              Rcpp::Nullable<Rcpp::NumericVector> pi_init = R_NilValue,
              long double lambda = 0.0,
              int itermax = 1000,
              double obj_tol = 1e-6) {
  // default and check pi_init --------------------------------
  arma::vec pi_start;
  if (pi_init.isNull()) {
    pi_start.set_size(lmat.n_rows);
    pi_start.fill(1.0 / (double)lmat.n_rows);
  } else {
    pi_start = Rcpp::as<arma::vec>(pi_init.get());
    if (pi_start.n_elem == 0) {
      Rcpp::stop("wem: pi_init must not be empty.");
    }
    if (!pi_start.is_finite() || (pi_start.min() < 0.0)) {
      Rcpp::stop("wem: pi_init must be finite and non-negative.");
    }
    if (arma::sum(pi_start) <= 0.0) {
      Rcpp::stop("wem: pi_init must have at least one positive element.");
    }
    pi_start = pi_start / arma::sum(pi_start);
  }

  // check input ----------------------------------------------
  int nind   = weight_vec.n_elem;
  int nclass = pi_start.n_elem;
  if (obj_tol < TOL) {
    Rcpp::stop("wem: obj_tol should be greater than 0.");
  }
  if (itermax < 0) {
    Rcpp::stop("wem: itermax should be greater than or equal to 0.");
  }
  if (lmat.n_rows != pi_start.n_elem) {
    Rcpp::stop("wem: lmat should have one row per element of pi_init.");
  }
  if (lmat.n_cols != weight_vec.n_elem) {
    Rcpp::stop("wem: lmat should have one column per element of weight_vec.");
  }
  if (lambda < 0.0) {
    Rcpp::stop("wem: lambda cannot be negative.");
  }

  // Run SQUAREM ------------------------------------------------
  int index       = 0;
  double err      = obj_tol + 1.0;
  arma::vec pivec = pi_start;
  double obj      = wem_obj(pivec, weight_vec, lmat, lambda);
  double old_obj  = obj;
  arma::mat etamat(nclass, nind);
  arma::vec nvec(nclass);
  arma::vec rn(nclass);
  arma::vec vn(nclass);
  double alpha_mpe1;
  double alpha_rre1;
  double alpha_hyb;
  double dot_rnvn;
  double wn;
  arma::vec pivec_n1(nclass);
  arma::vec pivec_n2(nclass);
  arma::vec pivec_sq(nclass);
  double obj_em;
  double obj_sq;
  double dot_rr;
  double dot_vv;
  bool accepted;

  while ((index < itermax) && (err > obj_tol)) {
    old_obj = obj;
    pivec_n2 = pivec;

    // update pivec twice
    wem_fixp(pivec_n2,
             lmat,
             etamat,
             nind,
             nclass,
             weight_vec,
             nvec,
             lambda);

    pivec_n1 = pivec_n2; // one update

    wem_fixp(pivec_n2,
             lmat,
             etamat,
             nind,
             nclass,
             weight_vec,
             nvec,
             lambda);
    // both updates done.

    // Plain EM (two steps) is the fallback. It never decreases the objective.
    obj_em = wem_obj(pivec_n2, weight_vec, lmat, lambda);

    // get rn and vn ------------------------
    rn = pivec_n1 - pivec;
    vn = pivec_n2 - 2.0 * pivec_n1 + pivec;
    dot_rr   = arma::dot(rn, rn);
    dot_vv   = arma::dot(vn, vn);
    dot_rnvn = arma::dot(rn, vn);

    // Try a SQUAREM step. alpha = -1 gives back pivec_n2, so only
    // extrapolate when alpha < -1, and backtrack toward -1 whenever the
    // step leaves the simplex or does worse than plain EM. If EM made no
    // progress (rn = 0, an exact fixed point), the alphas are 0/0, so skip.
    accepted = false;
    if ((dot_rr > 0.0) && (dot_vv > 0.0) && (dot_rnvn != 0.0)) {
      alpha_mpe1 = dot_rr / dot_rnvn;
      alpha_rre1 = dot_rnvn / dot_vv;
      wn = std::sqrt(alpha_rre1 / alpha_mpe1);
      alpha_hyb = wn * alpha_mpe1 + (1.0 - wn) * alpha_rre1;

      for (int bt = 0; (bt < 20) && std::isfinite(alpha_hyb) && (alpha_hyb < -1.0); bt++) {
        pivec_sq = pivec - (2.0 * alpha_hyb) * rn + std::pow(alpha_hyb, 2.0) * vn;
        if (pivec_sq.min() >= 0.0) {
          // one last fixed point -----------------
          wem_fixp(pivec_sq,
                   lmat,
                   etamat,
                   nind,
                   nclass,
                   weight_vec,
                   nvec,
                   lambda);
          obj_sq = wem_obj(pivec_sq, weight_vec, lmat, lambda);
          if (pivec_sq.is_finite() && std::isfinite(obj_sq) && (obj_sq >= obj_em)) {
            accepted = true;
            break;
          }
        }
        alpha_hyb = (alpha_hyb - 1.0) / 2.0;
      }
    }

    if (accepted) {
      pivec = pivec_sq;
      obj   = obj_sq;
    } else {
      pivec = pivec_n2;
      obj   = obj_em;
    }

    // update stopping criteria
    err = std::fabs(obj - old_obj);
    if (!std::isfinite(err)) {
      // e.g. obj and old_obj both -Inf; nothing more EM can do.
      err = (obj == old_obj) ? 0.0 : obj_tol + 1.0;
    }
    index++;
  }
  return pivec;
}
