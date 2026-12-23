\name{testData}
\alias{testData}
\alias{mydata}
\docType{data}
\title{Example case and control abundance and microbial networks}
\description{An example of the input objects accepted by NetMoss2.}
\usage{data(testData)}
\format{
A list named \code{mydata} containing five objects: case abundances,
control abundances, case network, control network, and sample metadata.
}
\examples{
data(testData)
lapply(mydata, dim)
}
\keyword{datasets}
