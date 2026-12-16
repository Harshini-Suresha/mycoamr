\name{panel_species}
\alias{panel_species}
\alias{panel_genes}
\title{Species panels and their genes}
\usage{
panel_species()

panel_genes(species)
}
\arguments{
\item{species}{Canonical fungal species name.}
}
\value{
\code{panel_species()}: character vector of canonical species names.
\code{panel_genes()}: character vector of gene names in that species' panel.
}
\description{
Thin reticulate wrappers over the Python panel definitions: the panels
themselves are not reimplemented in R. \code{panel_genes()} errors when no
panel exists for the species rather than returning an empty vector.
}
\examples{
panel_species()
panel_genes("Candida albicans")
}
