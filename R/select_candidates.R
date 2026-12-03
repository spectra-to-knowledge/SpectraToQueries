#' @title Compute absolute binary phi correlation matrix without warnings
#' @keywords internal
#' @noRd
compute_abs_phi <- function(neg_mat) {
  p <- ncol(neg_mat)
  phi_mat <- matrix(0.0, nrow = p, ncol = p)
  n <- nrow(neg_mat)
  if (n <= 1L || p == 0L) {
    return(phi_mat)
  }
  cs <- colSums(neg_mat)
  varying <- which(cs > 0L & cs < n)
  if (length(varying) == 1L) {
    phi_mat[varying, varying] <- 1.0
  } else if (length(varying) >= 2L) {
    sub_x <- neg_mat[, varying, drop = FALSE]
    storage.mode(sub_x) <- "double"
    p_vec <- cs[varying] / n
    sd_vec <- sqrt(p_vec * (1.0 - p_vec))
    cov_mat <- crossprod(sub_x) / n - tcrossprod(p_vec)
    phi_sub <- abs(cov_mat / tcrossprod(sd_vec))
    phi_sub[phi_sub > 1.0] <- 1.0
    diag(phi_sub) <- 1.0
    phi_mat[varying, varying] <- phi_sub
  }
  phi_mat
}

#' @title Select greedy hitting-set cover among 100%-recall diagnostic ions
#' @keywords internal
#' @noRd
select_hitting_set_ions <- function(cand_recall, neg_mat, ions_max) {
  selected <- integer(ions_max)
  n_sel <- 1L
  selected[1L] <- 1L
  diag_pool <- which(cand_recall == 1)
  if (length(diag_pool) == 0L) {
    return(selected[seq_len(n_sel)])
  }

  d_first <- diag_pool[1L]
  if (!(d_first %in% selected[seq_len(n_sel)]) && n_sel < ions_max) {
    n_sel <- n_sel + 1L
    selected[n_sel] <- d_first
  }
  diag_fp_vec <- neg_mat[, d_first]
  rem_diag <- setdiff(diag_pool, selected[seq_len(n_sel)])

  while (length(rem_diag) > 0L && any(diag_fp_vec) && n_sel < ions_max) {
    fp_after <- colSums(diag_fp_vec & neg_mat[, rem_diag, drop = FALSE])
    min_pos <- which.min(fp_after)
    if (fp_after[min_pos] < sum(diag_fp_vec)) {
      chosen_d <- rem_diag[min_pos]
      n_sel <- n_sel + 1L
      selected[n_sel] <- chosen_d
      diag_fp_vec <- diag_fp_vec & neg_mat[, chosen_d]
      rem_diag <- rem_diag[-min_pos]
    } else {
      break
    }
  }
  selected[seq_len(n_sel)]
}

#' @title Fill remaining ion slots via forward conjunctive MCC and mRMR
#' @keywords internal
#' @noRd
select_forward_mrmr_ions <- function(
  selected,
  cand_mcc,
  sub_mat,
  neg_mat,
  phi_mat,
  is_group,
  ions_max,
  mrmr_redundancy_weight = 0.3
) {
  n_pos <- sum(is_group)
  total_spectra <- nrow(sub_mat)
  neg_mask <- !is_group
  pos_mat <- sub_mat[is_group, , drop = FALSE]

  n_unique <- ncol(sub_mat)
  remaining <- setdiff(seq_len(n_unique), selected)
  n_sel <- length(selected)
  sel_buf <- integer(max(n_sel, ions_max))
  sel_buf[seq_len(n_sel)] <- selected

  max_active <- max(n_sel, ions_max) * 2L
  active_conjs <- vector("list", max_active)
  active_mccs <- numeric(max_active)
  n_active <- n_sel
  active_conjs[seq_len(n_sel)] <- lapply(selected, function(idx) sub_mat[, idx])
  active_mccs[seq_len(n_sel)] <- cand_mcc[selected]

  # Track raw which.max(mccs_k) across active conjunctions incrementally
  cache <- new.env(parent = emptyenv())
  cache$mcc <- rep(-Inf, n_unique)
  cache$k <- integer(n_unique)

  update_conj_cache <- function(ac_vec, k_id) {
    if (length(remaining) == 0L) {
      return(invisible(NULL))
    }
    ac_pos <- which(ac_vec[is_group])
    ac_neg <- which(ac_vec[neg_mask])
    tp_v <- if (length(ac_pos) > 0L) {
      colSums(pos_mat[ac_pos, remaining, drop = FALSE])
    } else {
      numeric(length(remaining))
    }
    fp_v <- if (length(ac_neg) > 0L) {
      colSums(neg_mat[ac_neg, remaining, drop = FALSE])
    } else {
      numeric(length(remaining))
    }
    mcc_v <- calc_mcc_vec(tp_v, fp_v, n_pos, total_spectra)
    better <- mcc_v > cache$mcc[remaining]
    if (any(better)) {
      idx_b <- remaining[better]
      cache$mcc[idx_b] <- mcc_v[better]
      cache$k[idx_b] <- k_id
    }
  }

  for (k_id in seq_len(n_active)) {
    update_conj_cache(active_conjs[[k_id]], k_id)
  }

  while (n_sel < ions_max && length(remaining) > 0L) {
    sel_view <- sel_buf[seq_len(n_sel)]
    redundancy <- rowMeans(phi_mat[remaining, sel_view, drop = FALSE])
    rk <- cache$k[remaining]
    rmcc <- cache$mcc[remaining]
    improved <- rk > 0L & rmcc > active_mccs[pmax(1L, rk)]
    best_conj_mcc <- cand_mcc[remaining]
    best_conj_mcc[improved] <- rmcc[improved]
    best_conj_k <- integer(length(remaining))
    best_conj_k[improved] <- rk[improved]

    scores <- best_conj_mcc - mrmr_redundancy_weight * redundancy
    best_pos <- which.max(scores)
    chosen <- remaining[best_pos]
    n_sel <- n_sel + 1L
    sel_buf[n_sel] <- chosen
    remaining <- remaining[-best_pos]

    chosen_vec <- sub_mat[, chosen]
    n_active <- n_active + 1L
    active_conjs[[n_active]] <- chosen_vec
    active_mccs[n_active] <- cand_mcc[chosen]
    update_conj_cache(chosen_vec, n_active)

    if (best_conj_mcc[best_pos] > cand_mcc[chosen]) {
      conj_vec <- active_conjs[[best_conj_k[best_pos]]] & chosen_vec
      n_active <- n_active + 1L
      active_conjs[[n_active]] <- conj_vec
      active_mccs[n_active] <- best_conj_mcc[best_pos]
      update_conj_cache(conj_vec, n_active)
    }
  }
  sel_buf[seq_len(n_sel)]
}

#' @title Identify first-occurrence unique columns in a binary matrix
#' @keywords internal
#' @noRd
dedup_binary_cols <- function(mat) {
  nc <- ncol(mat)
  if (nc <= 1L) {
    return(rep(TRUE, nc))
  }
  nr <- nrow(mat)
  if (nr == 0L) {
    return(c(TRUE, rep(FALSE, nc - 1L)))
  }

  cs <- colSums(mat)
  keep <- rep(TRUE, nc)
  dup_cs <- duplicated(cs) | duplicated(cs, fromLast = TRUE)
  if (!any(dup_cs)) {
    return(keep)
  }

  active <- which(dup_cs)
  c_cs <- cs[active]
  trivial <- c_cs == 0L | c_cs == nr
  if (any(trivial)) {
    for (v in c(0L, nr)) {
      t_idx <- active[c_cs == v]
      if (length(t_idx) > 1L) {
        keep[t_idx[-1L]] <- FALSE
      }
    }
    active <- active[!trivial]
  }
  if (length(active) <= 1L) {
    return(keep)
  }

  gid <- match(cs[active], cs[active])
  n_words <- (nr + 31L) %/% 32L
  for (w in seq_len(n_words)) {
    r1 <- (w - 1L) * 32L + 1L
    r2 <- min(w * 32L, nr)
    m <- length(active)
    chunk <- mat[r1:r2, active, drop = FALSE]
    len_r <- r2 - r1 + 1L
    if (len_r < 32L) {
      chunk <- rbind(chunk, matrix(FALSE, nrow = 32L - len_r, ncol = m))
    }
    word <- packBits(chunk, type = "integer")
    w_id <- match(word, word)
    comb <- as.double(gid) * (m + 1.0) + as.double(w_id)
    in_dup <- duplicated(comb) | duplicated(comb, fromLast = TRUE)
    if (!any(in_dup)) {
      return(keep)
    }
    active <- active[in_dup]
    gid <- match(comb[in_dup], comb[in_dup])
  }

  keep[active[duplicated(gid)]] <- FALSE
  keep
}

#' @title Select candidate ions via forward conjunction gain and mRMR
#' @keywords internal
#' @noRd
select_mrmr_ions <- function(
  cand_ions,
  cand_mcc,
  cand_recall,
  nz_mat,
  is_group,
  ions_max,
  mrmr_redundancy_weight = 0.3
) {
  n_cand <- length(cand_ions)
  if (n_cand <= 1L) {
    return(cand_ions)
  }

  is_frag <- is_frag_ion(cand_ions)
  ord <- order(cand_mcc, cand_recall, is_frag, decreasing = TRUE)
  cand_ions <- cand_ions[ord]
  cand_mcc <- cand_mcc[ord]
  cand_recall <- cand_recall[ord]

  # Deduplicate ions with identical binary presence/absence vectors
  sub_mat <- nz_mat[, cand_ions, drop = FALSE]
  keep_unique <- dedup_binary_cols(sub_mat)
  cand_ions <- cand_ions[keep_unique]
  cand_mcc <- cand_mcc[keep_unique]
  cand_recall <- cand_recall[keep_unique]
  sub_mat <- sub_mat[, keep_unique, drop = FALSE]

  if (length(cand_ions) <= ions_max) {
    return(cand_ions)
  }

  # False-positive (negative-class) binary phi correlation for redundancy
  neg_mat <- sub_mat[!is_group, , drop = FALSE]
  phi_mat <- compute_abs_phi(neg_mat)

  selected <- select_hitting_set_ions(cand_recall, neg_mat, ions_max)
  selected <- select_forward_mrmr_ions(
    selected = selected,
    cand_mcc = cand_mcc,
    sub_mat = sub_mat,
    neg_mat = neg_mat,
    phi_mat = phi_mat,
    is_group = is_group,
    ions_max = ions_max,
    mrmr_redundancy_weight = mrmr_redundancy_weight
  )

  cand_ions[selected]
}

#' @title Extract candidate ions by group with mRMR redundancy filtering
#' @keywords internal
#' @noRd
extract_candidate_ions <- function(
  merged_mat,
  total_spectra,
  n_skel_min,
  n_spec_min,
  ions_max,
  precision_min,
  recall_min,
  mcc_min,
  mrmr_redundancy_weight = 0.3
) {
  groups_vec <- normalize_skeleton_labels(rownames(merged_mat))
  group_counts_tab <- table(groups_vec)
  group_count_vec <- as.integer(group_counts_tab[groups_vec])

  # Count ion presence across all spectra so small-group FPs are included
  nz_mat <- if (is.logical(merged_mat)) merged_mat else merged_mat != 0
  col_counts <- colSums(nz_mat)
  keep_ions <- col_counts >= n_spec_min
  nz_mat <- nz_mat[, keep_ions, drop = FALSE]
  col_counts <- col_counts[keep_ions]

  keep_rows <- group_count_vec >= n_skel_min
  nz_sub <- nz_mat[keep_rows, , drop = FALSE]
  groups_sub <- groups_vec[keep_rows]
  if (nrow(nz_sub) == 0L || ncol(nz_sub) == 0L) {
    return(list())
  }

  counts_mat <- rowsum(+nz_sub, groups_sub, reorder = FALSE)
  nz_idx <- which(counts_mat > 0L, arr.ind = TRUE)
  if (nrow(nz_idx) == 0L) {
    return(list())
  }

  row_idx <- nz_idx[, 1L]
  col_idx <- nz_idx[, 2L]
  tp <- as.integer(counts_mat[nz_idx])
  group_count <- as.integer(group_counts_tab[rownames(counts_mat)][row_idx])
  count_per_ion <- as.integer(col_counts[col_idx])

  ions_df <- data.frame(
    group = rownames(counts_mat)[row_idx],
    group_count = group_count,
    ion = as.character(colnames(nz_mat))[col_idx],
    count_per_ion = count_per_ion,
    count_per_ion_per_group = tp,
    precision = tp / count_per_ion,
    recall = tp / group_count,
    mcc = calc_mcc_vec(
      tp = tp,
      fp = count_per_ion - tp,
      n_pos = group_count,
      total_spectra = total_spectra
    ),
    stringsAsFactors = FALSE
  )

  ions_df <- ions_df[
    ions_df$precision >= precision_min &
      ions_df$recall >= recall_min &
      ions_df$mcc >= mcc_min,
    ,
    drop = FALSE
  ]
  if (nrow(ions_df) == 0L) {
    return(list())
  }

  group_rows <- split(seq_len(nrow(ions_df)), ions_df$group)
  groups <- sort(names(group_rows), method = "radix")
  ions_list <- lapply(groups, function(g) {
    idx <- group_rows[[g]]
    select_mrmr_ions(
      cand_ions = ions_df$ion[idx],
      cand_mcc = ions_df$mcc[idx],
      cand_recall = ions_df$recall[idx],
      nz_mat = nz_mat,
      is_group = groups_vec == g,
      ions_max = ions_max,
      mrmr_redundancy_weight = mrmr_redundancy_weight
    )
  })
  names(ions_list) <- groups
  ions_list
}
