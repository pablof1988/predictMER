#' Reference DNA sequences of mercury resistance (mer) genes
#'
#' A reference dataset containing curated non-redundant DNA sequences of genes
#' associated with microbial mercury resistance and detoxification. The dataset
#' integrates sequences from the gene families \code{merA}, \code{merB},
#' \code{merC}, \code{merD}, \code{merE}, \code{merF}, \code{merG},
#' \code{merP}, \code{merR}, and \code{merT} gene families.
#'
#' Sequences were compiled from public genomic records available in the NCBI
#' databases. They include genes directly retrieved from RefSeq as well as
#' homologous sequences identified using TBLASTN and JACKHMMER searches and
#' subsequently recovered from GenBank genomic records.
#'
#' Each sequence is stored as a \code{\linkS4class{DNAStringSet}} object with
#' associated metadata accessible through
#' \code{\link[S4Vectors]{mcols}}.
#'
#' @format A \code{\linkS4class{DNAStringSet}} containing 4,154 DNA sequences.
#'
#' The metadata columns are:
#' \describe{
#'   \item{sequence_id}{Unique internal identifier assigned to each sequence
#'   (e.g. \code{seq1_merA}).}
#'
#'   \item{mer_cluster}{Reference cluster (merA_1, merA_2, or the
#'   biological family for the remaining genes).}
#'
#'   \item{mer_class}{Mercury resistance gene family
#'   (\code{merA}, \code{merB}, \code{merC}, \code{merD},
#'   \code{merE}, \code{merF}, \code{merG}, \code{merP},
#'   \code{merR}, or \code{merT}).}
#'
#'   \item{accession}{NCBI accession number from the source genomic record.}
#'
#'   \item{coordinates}{Genomic coordinates of the recovered sequence when
#'   available.}
#'
#'   \item{organism}{Source organism from which the sequence was obtained,
#'   when available.}
#'
#'   \item{gene_id}{ENTREZ GeneID, when available. Homology-derived sequences
#'   may not contain this information.}
#'
#'   \item{chromosome}{Chromosome, plasmid, or other genomic element reported
#'   in the original record, when available.}
#' }
#'
#' The dataset includes the following mercury resistance gene families:
#'
#' \tabular{lll}{
#' \strong{Gene} \tab \strong{Sequences} \tab \strong{Description}\cr
#' merA \tab 1419 \tab Encodes mercuric reductase, the key enzyme responsible for reducing Hg(II) to Hg(0).\cr
#' merB \tab 448 \tab Encodes an organomercurial lyase involved in breaking carbon–mercury bonds.\cr
#' merC \tab 110 \tab Encodes a membrane transport protein involved in mercury uptake.\cr
#' merD \tab 140 \tab Encodes a coregulatory protein that modulates expression of the mercury resistance operon.\cr
#' merE \tab 77 \tab Encodes a membrane transporter involved in the uptake of Hg(II) and some organomercurial compounds.\cr
#' merF \tab 61 \tab Encodes a membrane transport protein that facilitates mercury uptake into the cell.\cr
#' merG \tab 22 \tab Encodes a protein that reduces cell permeability to certain organomercurial compounds.\cr
#' merP \tab 198 \tab Encodes a periplasmic Hg(II)-binding protein that transfers mercury to membrane transporters.\cr
#' merR \tab 1510 \tab Encodes the main transcriptional regulator controlling expression of the mercury resistance operon.\cr
#' merT \tab 169 \tab Encodes a membrane transport protein involved in mercury uptake for detoxification.
#' }
#'
#' These genes participate in complementary functions involved in mercury
#' detoxification, including mercuric ion reduction, organomercurial
#' degradation, membrane transport of mercurial species, and transcriptional
#' regulation of the \emph{mer} operon.
#'
#' @source
#' National Center for Biotechnology Information (NCBI),
#' including RefSeq and GenBank genomic records. Additional homologous
#' sequences were identified using TBLASTN and JACKHMMER.
#'
#' @references
#' National Center for Biotechnology Information (NCBI).
#' Available at: https://www.ncbi.nlm.nih.gov/
#'
#' @examples
#' data(merSequences)
#' merSequences
#'
#' # To view all complete merSequences, you can install
#' # the Bioconductor DECIPHER package and then run:
#' \dontrun{
#' library(DECIPHER)
#' BrowseSeqs(merSequences)
#'
#' # Or exporting the data
#' writeXStringSet(x = merSequences, filepath = "merSequences.fasta",
#'                format = "fasta")
#' }
#'
#' # Obtaining metadata
#' metadata <- S4Vectors::mcols(merSequences)
#' metadata
#' # Retrieve all sequences belonging to a specific mer gene family
#' merSequences[metadata$mer_class == "merA"]
#'
#' # Retrieve a sequence using its simplified identifier
#' merSequences["seq1_merA"]
#'
#' # Retrieve the corresponding GeneID
#' metadata["seq1_merA", "gene_id"]
#'
#' # Retrieve a sequence using its GeneID
#' merSequences[which(metadata$gene_id == "76726134")]
#'
#' # Split the dataset into a DNAStringSetList object by mer gene family
#' splitMerSequences <- split(merSequences, metadata$mer_class)
#' class(splitMerSequences)
#' splitMerSequences$merT
#'
#' @format An object of class "DNAStringSet"
#' @usage data("merSequences")
"merSequences"
