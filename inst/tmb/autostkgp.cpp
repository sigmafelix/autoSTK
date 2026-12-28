#include <TMB.hpp>

// Exponential space-time covariance plus independent measurement error.
template<class Type>
Type objective_function<Type>::operator() () {
  DATA_VECTOR(y);
  DATA_MATRIX(distance);
  PARAMETER(mu);
  PARAMETER(log_range);
  PARAMETER(log_sill);
  PARAMETER(log_noise);
  matrix<Type> K(y.size(), y.size());
  for (int i = 0; i < y.size(); ++i) {
    for (int j = 0; j < y.size(); ++j)
      K(i,j) = exp(log_sill - distance(i,j) / exp(log_range));
    K(i,i) += exp(log_noise);
  }
  vector<Type> residual = y - mu;
  return density::MVNORM(K)(residual);
}
