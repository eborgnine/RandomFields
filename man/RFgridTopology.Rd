\name{RFgridTopology}
\alias{RFgridTopology}
\alias{RFgridTopology-class}
\alias{as.matrix.RFgridTopology}
\title{Class \code{RFgridTopology}}
\description{
  Definition of a regular grid by cell-centre offsets, cell sizes and
  the number of cells in each dimension. Replaces the former dependence
  on \code{sp::GridTopology}.
}
\usage{
RFgridTopology(cellcentre.offset, cellsize, cells.dim)
}
\arguments{
  \item{cellcentre.offset}{numeric vector; coordinates of the centre of
    the first cell in each dimension}
  \item{cellsize}{numeric vector; cell size in each dimension}
  \item{cells.dim}{integer vector; number of cells in each dimension}
}
\value{
  An object of class \code{"RFgridTopology"}.
}
\section{Slots}{
  \describe{
    \item{\code{cellcentre.offset}:}{numeric}
    \item{\code{cellsize}:}{numeric}
    \item{\code{cells.dim}:}{integer}
  }
}
\seealso{
  \code{\link{RFspatialGridDataFrame-class}},
  \code{\link{RFgridDataFrame-class}},
  \code{\link{RFsimulate}}
}
\examples{
g <- RFgridTopology(c(0, 0), c(1, 0.5), c(10, 20))
as.matrix(g)
}
\keyword{classes}
\keyword{spatial}
