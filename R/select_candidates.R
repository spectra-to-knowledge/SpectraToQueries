#' @name select-candidates-internal
#' @title Candidate Preselection: Bit-Packed Deduplication and Forward mRMR
#' @description Filters candidate ions per class, removes identical binary
#'   incidence columns using 32-bit `packBits()` hashing, applies a greedy
#'   hitting-set cover on 100%-recall ions, and selects remaining slots by
#'   conjunctive MCC minus negative-class binary phi redundancy.
#' @details
#'   * mRMR objective at step `t`:
#'     `max(MCC(j), max_a MCC(a & j)) - lambda * mean_{s in S} |phi(j, s)|`,
#'     where `phi` is computed over non-target spectra only via sparse
#'     positive-row `.colSums()` over logical varying columns.
#'   * 32-bit deduplication partitions columns by popcount first, then hashes
#'     32-row chunks via `packBits(..., type = "integer")`, eliminating early
#'     unique columns without full matrix comparison.
#'   * Complexity: `O(M * N / 32)` worst-case dedup and `O(K_max * M * N)`
#'     forward mRMR over column-major logical matrices.
#' @keywords internal
#' @noRd
NULL

bitpack_word_bits <- 32L

#' @title Precompute negative-class column proportions, SDs, and variance mask
#' @keywords internal
#' @noRd
binary_col_stats <- function(neg_mat) {
  n <- nrow(neg_mat)
  neg_cs <- .colSums(neg_mat, n, ncol(neg_mat))
  p_vec <- neg_cs / n
  list(
    p_vec = p_vec,
    sd_vec = sqrt(p_vec * (1.0 - p_vec)),
    varying_mask = neg_cs > 0L & neg_cs < n
  )
}

#' @title Compute absolute binary phi correlations against target columns
#' @keywords internal
#' @noRd
compute_abs_phi_to_cols <- function(
  neg_mat,
  target_idx,
  p_vec = NULL,
  sd_vec = NULL,
  varying_mask = NULL
) {
  p <- ncol(neg_mat)
  k <- length(target_idx)
  out <- matrix(0.0, nrow = p, ncol = k)
  n <- nrow(neg_mat)
  if (n <= 1L || p == 0L || k == 0L) {
    return(out)
  }
  if (is.null(p_vec)) {
    stats <- binary_col_stats(neg_mat)
    p_vec <- stats$p_vec
    sd_vec <- stats$sd_vec
    varying_mask <- stats$varying_mask
  }
  var_rows <- which(varying_mask)
  n_var <- length(var_rows)
  if (n_var == 0L) {
    return(out)
  }
  p_var <- p_vec[var_rows]
  sd_var <- sd_vec[var_rows]
  for (m in seq_len(k)) {
    j <- target_idx[m]
    if (!varying_mask[j]) {
      next
    }
    ones_j <- which(neg_mat[, j])
    co_occ <- .colSums(
      neg_mat[ones_j, var_rows, drop = FALSE],
      length(ones_j),
      n_var
    )
    cov_v <- co_occ / n - p_var * p_vec[j]
    phi_v <- abs(cov_v / (sd_var * sd_vec[j]))
    phi_v[phi_v > 1.0] <- 1.0
    out[var_rows, m] <- phi_v
    out[j, m] <- 1.0
  }
  out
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
  fp_idx <- which(neg_mat[, d_first])
  rem_diag <- setdiff(diag_pool, selected[seq_len(n_sel)])

  while (length(rem_diag) > 0L && length(fp_idx) > 0L && n_sel < ions_max) {
    fp_after <- .colSums(
      neg_mat[fp_idx, rem_diag, drop = FALSE],
      length(fp_idx),
      length(rem_diag)
    )
    min_pos <- which.min(fp_after)
    if (fp_after[min_pos] < length(fp_idx)) {
      chosen_d <- rem_diag[min_pos]
      n_sel <- n_sel + 1L
      selected[n_sel] <- chosen_d
      fp_idx <- fp_idx[neg_mat[fp_idx, chosen_d]]
      rem_diag <- rem_diag[-min_pos]
    } else {
      break
    }
  }
  selected[seq_len(n_sel)]
}

#' @title Update incremental conjunction MCC cache with a new active vector
#' @keywords internal
#' @noRd
update_conj_cache <- function(
  cache,
  ac_vec,
  ac_mcc,
  k_id,
  remaining,
  is_group,
  neg_mask,
  pos_mat,
  neg_mat,
  n_pos,
  total_spectra
) {
  ac_pos <- which(ac_vec[is_group])
  ac_neg <- which(ac_vec[neg_mask])
  n_rem <- length(remaining)
  tp_v <- if (length(ac_pos) > 0L) {
    .colSums(pos_mat[ac_pos, remaining, drop = FALSE], length(ac_pos), n_rem)
  } else {
    numeric(n_rem)
  }
  fp_v <- if (length(ac_neg) > 0L) {
    .colSums(neg_mat[ac_neg, remaining, drop = FALSE], length(ac_neg), n_rem)
  } else {
    numeric(n_rem)
  }
  mcc_v <- calc_mcc_counts_fast(
    tp_v,
    fp_v,
    as.numeric(n_pos),
    as.numeric(total_spectra)
  )
  better <- mcc_v > ac_mcc & mcc_v > cache$mcc[remaining]
  if (any(better)) {
    idx_b <- remaining[better]
    cache$mcc[idx_b] <- mcc_v[better]
    cache$k[idx_b] <- k_id
  }
}

#' @title Precompute negative-class phi state for forward mRMR selection
#' @keywords internal
#' @noRd
init_mrmr_phi_state <- function(neg_mat, selected) {
  stats <- binary_col_stats(neg_mat)
  phi_sum <- rowSums(compute_abs_phi_to_cols(
    neg_mat = neg_mat,
    target_idx = selected,
    p_vec = stats$p_vec,
    sd_vec = stats$sd_vec,
    varying_mask = stats$varying_mask
  ))
  list(
    p_vec = stats$p_vec,
    sd_vec = stats$sd_vec,
    varying_mask = stats$varying_mask,
    phi_sum = phi_sum
  )
}

#' @title Fill remaining ion slots via forward conjunctive MCC and mRMR
#' @keywords internal
#' @noRd
select_forward_mrmr_ions <- function(
  selected,
  cand_mcc,
  sub_mat,
  neg_mat,
  is_group,
  ions_max,
  mrmr_redundancy_weight = default_mrmr_redundancy_weight
) {
  n_pos <- sum(is_group)
  total_spectra <- nrow(sub_mat)
  neg_mask <- !is_group
  pos_mat <- sub_mat[is_group, , drop = FALSE]

  n_unique <- ncol(sub_mat)
  remaining <- setdiff(seq_len(n_unique), selected)
  n_sel <- length(selected)
  if (n_sel >= ions_max || length(remaining) == 0L) {
    return(selected)
  }
  sel_buf <- integer(ions_max)
  sel_buf[seq_len(n_sel)] <- selected

  max_active <- ions_max * 2L
  active_conjs <- vector("list", max_active)
  active_mccs <- numeric(max_active)
  n_active <- n_sel
  active_conjs[seq_len(n_sel)] <- lapply(selected, function(idx) sub_mat[, idx])
  active_mccs[seq_len(n_sel)] <- cand_mcc[selected]

  # Track best strictly improving conjunction (mcc(a&c) > mcc(a)) per candidate
  cache <- new.env(parent = emptyenv())
  cache$mcc <- rep(-Inf, n_unique)
  cache$k <- integer(n_unique)

  for (k_id in seq_len(n_active)) {
    update_conj_cache(
      cache,
      active_conjs[[k_id]],
      active_mccs[k_id],
      k_id,
      remaining,
      is_group,
      neg_mask,
      pos_mat,
      neg_mat,
      n_pos,
      total_spectra
    )
  }

  use_phi <- mrmr_redundancy_weight > 0 && nrow(neg_mat) > 1L
  phi_st <- if (use_phi) init_mrmr_phi_state(neg_mat, selected) else NULL

  while (n_sel < ions_max && length(remaining) > 0L) {
    redundancy <- if (use_phi) phi_st$phi_sum[remaining] / n_sel else 0.0
    rk <- cache$k[remaining]
    rmcc <- cache$mcc[remaining]
    improved <- rk > 0L & rmcc > cand_mcc[remaining]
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

    if (n_sel >= ions_max || length(remaining) == 0L) {
      break
    }

    if (use_phi) {
      phi_st$phi_sum <- phi_st$phi_sum +
        compute_abs_phi_to_cols(
          neg_mat = neg_mat,
          target_idx = chosen,
          p_vec = phi_st$p_vec,
          sd_vec = phi_st$sd_vec,
          varying_mask = phi_st$varying_mask
        )[, 1L]
    }

    chosen_vec <- sub_mat[, chosen]
    n_active <- n_active + 1L
    active_conjs[[n_active]] <- chosen_vec
    active_mccs[n_active] <- cand_mcc[chosen]
    update_conj_cache(
      cache,
      chosen_vec,
      cand_mcc[chosen],
      n_active,
      remaining,
      is_group,
      neg_mask,
      pos_mat,
      neg_mat,
      n_pos,
      total_spectra
    )

    if (best_conj_k[best_pos] > 0L) {
      conj_vec <- active_conjs[[best_conj_k[best_pos]]] & chosen_vec
      n_active <- n_active + 1L
      active_conjs[[n_active]] <- conj_vec
      active_mccs[n_active] <- best_conj_mcc[best_pos]
      update_conj_cache(
        cache,
        conj_vec,
        best_conj_mcc[best_pos],
        n_active,
        remaining,
        is_group,
        neg_mask,
        pos_mat,
        neg_mat,
        n_pos,
        total_spectra
      )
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
  n_words <- (nr + bitpack_word_bits - 1L) %/% bitpack_word_bits
  for (w in seq_len(n_words)) {
    r1 <- (w - 1L) * bitpack_word_bits + 1L
    r2 <- min(w * bitpack_word_bits, nr)
    m <- length(active)
    chunk <- mat[r1:r2, active, drop = FALSE]
    len_r <- r2 - r1 + 1L
    if (len_r < bitpack_word_bits) {
      chunk <- rbind(
        chunk,
        matrix(FALSE, nrow = bitpack_word_bits - len_r, ncol = m)
      )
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
  mrmr_redundancy_weight = default_mrmr_redundancy_weight,
  cand_col_idx = NULL
) {
  n_cand <- length(cand_ions)
  if (n_cand <= 1L) {
    return(cand_ions)
  }

  is_frag <- is_frag_ion(cand_ions)
  ion_prefix <- strip_ion_suffix(cand_ions, is_frag)
  ion_num <- suppressWarnings(as.numeric(ion_prefix))
  ord <- order(-cand_mcc, -cand_recall, !is_frag, ion_num, cand_ions)
  cand_ions <- cand_ions[ord]
  cand_mcc <- cand_mcc[ord]
  cand_recall <- cand_recall[ord]

  # Deduplicate ions with identical binary presence/absence vectors
  sub_mat <- if (is.null(cand_col_idx)) {
    nz_mat[, cand_ions, drop = FALSE]
  } else {
    nz_mat[, cand_col_idx[ord], drop = FALSE]
  }
  keep_unique <- dedup_binary_cols(sub_mat)
  if (!all(keep_unique)) {
    cand_ions <- cand_ions[keep_unique]
    cand_mcc <- cand_mcc[keep_unique]
    cand_recall <- cand_recall[keep_unique]
    sub_mat <- sub_mat[, keep_unique, drop = FALSE]
  }

  if (length(cand_ions) <= ions_max) {
    return(cand_ions)
  }

  # False-positive (negative-class) binary phi correlation for redundancy
  neg_mat <- sub_mat[!is_group, , drop = FALSE]

  selected <- select_hitting_set_ions(cand_recall, neg_mat, ions_max)
  selected <- select_forward_mrmr_ions(
    selected = selected,
    cand_mcc = cand_mcc,
    sub_mat = sub_mat,
    neg_mat = neg_mat,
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
  mrmr_redundancy_weight = default_mrmr_redundancy_weight,
  exclude_groups = character(0),
  only_groups = NULL
) {
  groups_vec <- normalize_skeleton_labels(rownames(merged_mat))
  if (anyNA(groups_vec)) {
    labeled <- !is.na(groups_vec)
    merged_mat <- merged_mat[labeled, , drop = FALSE]
    groups_vec <- groups_vec[labeled]
  }
  group_counts_tab <- table(groups_vec)
  group_count_vec <- as.integer(group_counts_tab[groups_vec])

  # Count ion presence across all spectra so small-group FPs are included
  nz_mat <- !is.na(merged_mat) &
    (if (is.logical(merged_mat)) merged_mat else merged_mat != 0)
  col_counts <- .colSums(nz_mat, nrow(nz_mat), ncol(nz_mat))
  keep_ions <- col_counts >= n_spec_min
  nz_mat <- nz_mat[, keep_ions, drop = FALSE]
  col_counts <- col_counts[keep_ions]

  keep_rows <- !is.na(group_count_vec) & group_count_vec >= n_skel_min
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
    col_idx = col_idx,
    ion = as.character(colnames(nz_mat))[col_idx],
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
      ions_df$mcc >= mcc_min &
      !(ions_df$group %in% exclude_groups) &
      (is.null(only_groups) | ions_df$group %in% only_groups),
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
      mrmr_redundancy_weight = mrmr_redundancy_weight,
      cand_col_idx = ions_df$col_idx[idx]
    )
  })
  names(ions_list) <- groups
  ions_list
}
