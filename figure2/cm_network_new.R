cm_network_new <- function (NMFres, Corres, ...) 
{
  var_args <- list(...)
  top_n <- if (!is.null(var_args[["top_n"]])) 
    var_args[["top_n"]]
  else 10
  corr <- if (!is.null(var_args[["corr"]])) 
    var_args[["corr"]]
  else 0.2
  fdr <- if (!is.null(var_args[["pval_fdr"]])) 
    var_args[["pval_fdr"]]
  else 0.05
  listA = Corres[, c("subCluster1", "majorCluster1")]
  listB = Corres[, c("subCluster2", "majorCluster2")]
  colnames(listA) = c("subCluster", "majorCluster")
  colnames(listB) = c("subCluster", "majorCluster")
  ann = rbind(listA, listB)
  ann = ann[!duplicated(ann$subCluster), ]
  rownames(ann) = ann$subCluster
  w <- basis(NMFres)
  if (is.null(colnames(w))) {
    colnames(w) <- sprintf("CM%02d", 1:ncol(w))
    rownames(coef(NMF_K12)) <- sprintf("CM%02d", 1:ncol(w))
    colnames(basis(NMF_K12)) <- sprintf("CM%02d", 1:ncol(w))
  }
  sorted_colnames <- order(colnames(w))
  w <- w[, sorted_colnames]
  weight <- reshape2::melt(w)
  colnames(weight) <- c("subCluster", "cm", "weight")
  weight <- weight %>% group_by(cm) %>% arrange(cm, desc(weight)) %>% 
    ungroup()
  weight <- weight %>% group_by(cm) %>% arrange(desc(weight)) %>% 
    slice(1:top_n) %>% ungroup()
  meta_sc = data.frame(subCluster = c(Corres$subCluster1, 
                                      Corres$subCluster2), majorCluster = c(Corres$majorCluster1, 
                                                                            Corres$majorCluster2))
  meta_sc <- meta_sc[!duplicated(meta_sc$subCluster), ]
  rownames(meta_sc) <- meta_sc$subCluster
  meta_sc <- meta_sc[order(meta_sc$subCluster), ]
  cdt1 <- Corres$correlation > corr
  cdt2 <- Corres$pval_fdr <= fdr
  pl_df <- Corres[cdt1 & cdt2, ]
  n_all <- nrow(meta_sc)
  spe_cutoff <- 1 - ((top_n - 1) * 2 - 1)/((n_all - 1) * 2 - 
                                             1)
  cdt3 <- pl_df$spe >= spe_cutoff
  pl_df <- pl_df[cdt3, ]
  graph <- graph_from_data_frame(pl_df, directed = FALSE)
  node_global <- V(graph)$name
  node_global <- data.frame(subCluster = node_global, majorCluster = meta_sc$majorCluster[match(node_global, 
                                                                                                meta_sc$subCluster)])
  node_global <- node_global[order(node_global$subCluster), 
  ]
  node_each <- matrix(NA, nrow = 0, ncol = 2) %>% as.data.frame()
  colnames(node_each) <- c("cm", "subCluster")
  edge_each <- matrix(NA, nrow = 0, ncol = ncol(pl_df) + 1) %>% 
    as.data.frame()
  colnames(edge_each) <- c("cm", colnames(pl_df))
  for (cm in unique(weight$cm)) {
    sub_graph <- subgraph(graph, vids = intersect(V(graph)$name, 
                                                  weight$subCluster[weight$cm == cm]))
    sub_graph <- igraph::delete.vertices(sub_graph, V(sub_graph)[igraph::degree(sub_graph) == 
                                                           0])
    if (length(V(sub_graph)) != 0) {
      tmp1 <- data.frame(cm = cm, subCluster = V(sub_graph)$name)
      node_each <- rbind(node_each, tmp1)
      tmp2 <- pl_df[(pl_df$subCluster1 %in% tmp1$subCluster) & 
                      (pl_df$subCluster2 %in% tmp1$subCluster), ]
      edge_each <- rbind(edge_each, data.frame(cm = cm, 
                                               tmp2))
    }
  }
  node_each$majorCluster <- meta_sc$majorCluster[match(node_each$subCluster, 
                                                       meta_sc$subCluster)]
  rownames(edge_each) <- NULL
  weight = merge(node_each, weight)
  weight = weight[order(weight$cm, -weight$weight), ]
  rownames(weight) = as.list(1:nrow(weight))
  cm_network <- list(list(node_global, pl_df), list(node_each, 
                                                    edge_each), NMFres, weight, ann)
  names(cm_network) <- c("global", "each", "raw", "filter", 
                         "ann")
  names(cm_network$global) <- c("node", "edge")
  names(cm_network$each) <- c("node", "edge")
  return(cm_network)
}
