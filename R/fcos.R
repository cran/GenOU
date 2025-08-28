#'@title Function calculating basis cosine function
#'
#'@description This function computes the normalized cosine function.
#'
#'@param s    Parameter of function
#'
#'@return \item{f}{Normalized cosine function}
#'
#'@keywords internal
#'
#'@export

fcos <- function(s)
  {
  f=sqrt(2) * cos(2 * pi * s)
  return( f)
}
