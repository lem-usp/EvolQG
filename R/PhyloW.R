#'Calculates ancestral states of some statistic
#'
#'Calculates weighted average of covariances matrices along a phylogeny, returning a withing-group covariance matrice for each node.
#'
#'@param tree phylogenetic tree
#'@param tip.data list of tip nodes covariance matrices (or vectors or numbers). It can also be a list of
#'posterior samples, one per tip, all with the same number of draws and the same layout: traits x traits x draws
#'arrays, as in \code{stanimal::fit_draws(fit)$G}, or \code{mcmc_sample} objects.
#'@param tip.sample.size vector of tip nodes sample sizes. If named, names must match the tip labels (order does not matter); if unnamed, it must be in the same order as \code{tip.data}.
#'@return list with calculated within-group matrices, using labels or numbers from tree. If \code{tip.data} is a
#'list of posterior samples, each element is a sample in the layout and class of the input, holding the weighted
#'average of the tips draw by draw (draw i of a node is the average of draw i of its descendants).
#'@details The weighted average is linear, so for samples it is computed on the whole arrays at once and gives
#'exactly what a loop over the draws gives.
#'@note Internal node names are taken from \code{tree$node.label}. If these are missing, empty, repeated
#'(e.g. bootstrap support values) or repeat a tip label, they cannot identify nodes, so a warning is issued
#'and all internal nodes are named by their node numbers instead.
#'@export
#'@importFrom ape reorder.phylo
#'@import plyr
#'@examples
#'library(ape)
#'data(dentus)
#'data(dentus.tree)
#'tree <- dentus.tree
#'mat.list <- dlply(dentus, 'species', function(x) cov(x[,1:4]))
#'sample.sizes <- runif(length(tree$tip.label), 15, 20)
#'PhyloW(tree, mat.list, sample.sizes)

PhyloW <- function(tree, tip.data, tip.sample.size = NULL){
  .check_not_fit(tip.data, "tip.data")
  sample.class <- .tip_sample_class(tip.data, "tip.data")
  # samples: arithmetic on the bare arrays, draw i of a node uses draw i of each tip
  if(!is.null(sample.class)) tip.data <- lapply(tip.data, unclass)
  node.names <- .phylo_node_names(tree)
  if(!all(tree$tip.label %in% names(tip.data))) stop("All tip labels must be in stat list.")
  if(is.null(tip.sample.size)){
    tip.sample.size <- rep(1, length(tip.data))
    names(tip.sample.size) <- names(tip.data)
  } else if(is.null(names(tip.sample.size))){
    if(length(tip.sample.size) != length(tip.data))
      stop("tip.sample.size must have one value per element of tip.data.")
    names(tip.sample.size) <- names(tip.data)
  } else if(!all(tree$tip.label %in% names(tip.sample.size))){
    stop("All tip labels must be in names(tip.sample.size).")
  }
  tip.sample.size <- as.list(tip.sample.size)
  ancestral.stats <- tip.data
  node.order <- unique(reorder(tree, "postorder")$edge[,1])
  for (node in node.order){
      descendants.list <- node.names[tree$edge[which(tree$edge[,1]==node),2]]
      ponderados <- Map('*', ancestral.stats[descendants.list], tip.sample.size[descendants.list])
      tip.sample.size[[node.names[node]]] <- Reduce("+", tip.sample.size[descendants.list])
      ancestral.stats[[node.names[node]]] <- Reduce("+", ponderados)/
                                              tip.sample.size[[node.names[node]]]
  }
  if(identical(sample.class, "mcmc_sample"))
    ancestral.stats <- lapply(ancestral.stats, function(x){ class(x) <- "mcmc_sample"; x })
  return(ancestral.stats)
}

# Names for all nodes of a tree (tips first, then internal nodes, indexed by node
# number). Internal nodes use tree$node.label when it identifies them uniquely and
# their node numbers otherwise (with a warning when labels exist but are unusable).
.phylo_node_names <- function(tree){
  n.tips <- length(tree$tip.label)
  if(anyDuplicated(tree$tip.label))
    stop("Tip labels must be unique.")
  internal <- as.character(n.tips + seq_len(tree$Nnode))
  if(!is.null(tree$node.label)){
    labels <- as.character(tree$node.label)
    if(any(is.na(labels) | labels == "") || anyDuplicated(labels) ||
       any(labels %in% tree$tip.label)){
      warning(structure(class = c("evolqg_node_labels", "warning", "condition"),
        list(message = paste0("tree$node.label has missing, empty or repeated labels (or labels equal ",
                              "to tip labels); using node numbers to name internal nodes."),
             call = NULL)))
    } else internal <- labels
  }
  c(tree$tip.label, internal)
}

# Private helpers for the functions that take a list of posterior samples (one
# per tip or node) -------------------------------------------------------------

# NULL when `x` is an ordinary list (matrices, vectors, numbers). When every
# element is a posterior sample it returns "mcmc_sample" or "array" (the layout
# shared by all of them). Mixing samples with single matrices, different
# numbers of draws and different layouts are errors.
.tip_sample_class <- function(x, arg = "tip.data"){
  if(!is.list(x) || length(x) == 0L) return(NULL)
  is.samp <- vapply(x, .is_sample, logical(1))
  if(!any(is.samp)) return(NULL)
  if(!all(is.samp))
    stop("`", arg, "` mixes posterior samples (", paste(names(x)[is.samp], collapse = ", "),
         ") with single matrices (", paste(names(x)[!is.samp], collapse = ", "),
         "): give a sample for every element or a single matrix for every element.", call. = FALSE)
  for(i in seq_along(x)) .check_not_fit(x[[i]], arg)
  n <- vapply(x, .n_draws, numeric(1))
  if(length(unique(n)) != 1L)
    stop("all samples in `", arg, "` must have the same number of draws (they have ",
         paste(unique(n), collapse = ", "), ").", call. = FALSE)
  layouts <- vapply(x, function(s) .sample_layout(s), character(1))
  if(length(unique(layouts)) != 1L)
    stop("all samples in `", arg, "` must have the same layout (traits x traits x draws, or mcmc_sample).",
         call. = FALSE)
  if(layouts[1] == "draws_first") "mcmc_sample" else "array"
}

# Evaluates `expr`, holding back every warning. Returns the value with the
# attribute "evolqg_warnings" (all messages). Used to emit one warning with a
# count instead of one per draw.
.collect_warnings <- function(expr){
  msgs <- character(0)
  value <- withCallingHandlers(expr, warning = function(w){
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = msgs)
}

# One warning that says how many draws warned and gives the commonest message.
.warn_collapsed <- function(msgs, n.draws, what = "posterior draws"){
  if(length(msgs) == 0L) return(invisible(NULL))
  top <- names(sort(table(msgs), decreasing = TRUE))[1]
  warning(length(msgs), " warning(s) in ", n.draws, " ", what, ". Most common: ", top, call. = FALSE)
}
