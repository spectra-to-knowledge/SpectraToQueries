#' @name annotate-formula-internal
#' @title Subformula Enumeration, RDBE, and Closed-Form Hydrogen Inversion
#' @description Derives precursor ion formulas from `INCHI`/`FORMULA` plus
#'   `ADDUCT`, enumerates heavy-atom subformula cores sorted by monoisotopic
#'   mass, and annotates MS2 peaks with their closest valid subformula.
#' @details
#'   * Closed-form H inversion: for each heavy-atom core mass `m_c` and peak
#'     `mz`, the nearest integer hydrogen count is
#'     `h = round((mz - e_shift - m_c) / m_H)`, where
#'     `e_shift = -charge * electron_mass_da`.
#'   * Exact mass-window pruning: a core can match peak `mz` within `tol` with
#'     `0 <= h <= h_max` only if
#'     `mz - e_shift - tol - h_max * m_H <= m_c <= mz - e_shift + tol` (plus
#'     `search_window_pad()`), located via `findInterval()` on sorted masses.
#'   * RDBE constraint: `RDBE = (C + Si) - (H + F + Cl + Br + I + Na + K) / 2 +
#'     (N + P + B) / 2 + 1 >= -0.5`; ties in `round(err, 9)` favor even-electron
#'     ions (half-integer RDBE), then the original enumeration index `orig_idx`.
#'   * Complexity: `O(P log C + sum |W_i|)` with `O(C)` core cache instead of
#'     `O(P * C)` dense `outer()`/`sweep()` matrices.
#' @keywords internal
#' @noRd
NULL

element_masses_da <- c(
  C = 12.0,
  H = 1.00782503207,
  N = 14.0030740048,
  O = 15.99491461956,
  S = 31.97207100,
  P = 30.97376163,
  F = 18.99840322,
  Cl = 34.96885268,
  Br = 78.9183371,
  I = 126.904473,
  Si = 27.9769265325,
  B = 11.0093054,
  Na = 22.9897692809,
  K = 38.96370668
)
electron_mass_da <- 0.00054857990946

#' @title Parse a molecular formula into element counts
#' @description Parses Hill-like formulas such as `"C20H25N2O"`. Returns a
#'   named integer vector, or `NULL` when the formula is empty, malformed, or
#'   contains an element without a known mass.
#' @keywords internal
#' @noRd
parse_formula <- function(formula) {
  if (length(formula) != 1L || is.na(formula) || !nzchar(formula)) {
    return(NULL)
  }
  if (!grepl("^([A-Z][a-z]?[0-9]*)+$", formula)) {
    return(NULL)
  }
  parts <- regmatches(formula, gregexpr("[A-Z][a-z]?[0-9]*", formula))[[1L]]
  els <- sub("[0-9]+$", "", parts)
  n <- suppressWarnings(as.integer(sub("^[A-Za-z]+", "", parts)))
  n[is.na(n)] <- 1L
  if (!all(els %in% names(element_masses_da))) {
    return(NULL)
  }
  counts <- tapply(n, factor(els, levels = unique(els)), sum)
  stats::setNames(as.integer(counts), names(counts))
}

#' @title Add (or subtract) element count vectors
#' @keywords internal
#' @noRd
formula_add <- function(a, b, sign = 1L) {
  els <- union(names(a), names(b))
  out <- stats::setNames(integer(length(els)), els)
  out[names(a)] <- out[names(a)] + a
  out[names(b)] <- out[names(b)] + sign * b
  out
}

#' @title Monoisotopic mass of element counts (neutral)
#' @keywords internal
#' @noRd
formula_mass <- function(counts) {
  sum(counts * element_masses_da[names(counts)])
}

#' @title Extract the main-layer formula, charge and proton shift from InChI
#' @description Returns `list(counts, charge)` for the largest component (by
#'   carbon count) of a standard InChI, applying the `/p` proton layer to the
#'   hydrogen count and the charge, or `NULL` when it cannot be parsed.
#' @keywords internal
#' @noRd
parse_inchi_formula <- function(inchi) {
  if (length(inchi) != 1L || is.na(inchi) || !startsWith(inchi, "InChI=")) {
    return(NULL)
  }
  layers <- strsplit(sub("^InChI=1S?/", "", inchi), "/", fixed = TRUE)[[1L]]
  if (length(layers) == 0L || !nzchar(layers[[1L]])) {
    return(NULL)
  }
  raw_comps <- strsplit(layers[[1L]], ".", fixed = TRUE)[[1L]]
  mults <- vapply(
    raw_comps,
    function(cp) {
      m <- regmatches(cp, regexpr("^[0-9]+", cp))
      if (length(m) == 1L && nzchar(m)) as.integer(m) else 1L
    },
    integer(1L),
    USE.NAMES = FALSE
  )
  # Strip stoichiometric multipliers such as "2C3H7O" for monomer counts
  comps <- sub("^[0-9]+", "", raw_comps)
  parsed <- lapply(comps, parse_formula)
  ok <- !vapply(parsed, is.null, logical(1L))
  if (!any(ok)) {
    return(NULL)
  }
  n_c <- vapply(
    parsed,
    function(x) if (is.null(x) || is.na(x["C"])) 0L else x[["C"]],
    integer(1L)
  )
  n_c[!ok] <- -1L
  main <- which.max(n_c)
  counts <- parsed[[main]]
  mult_main <- mults[[main]]
  charge <- 0L
  q_layer <- layers[startsWith(layers, "q")]
  if (length(q_layer) == 1L) {
    q_vals <- strsplit(sub("^q", "", q_layer), ";", fixed = TRUE)[[1L]]
    q_tok <- if (main <= length(q_vals)) q_vals[[main]] else ""
    q_tok <- sub("^[0-9]+\\*", "", q_tok)
    q_main <- suppressWarnings(as.integer(q_tok))
    if (!is.na(q_main)) {
      charge <- q_main
    }
  }
  p_layer <- layers[startsWith(layers, "p")]
  p_val <- 0L
  if (length(p_layer) == 1L) {
    pv <- suppressWarnings(as.integer(sub("^p", "", p_layer)))
    if (!is.na(pv)) {
      p_val <- pv
    }
  }
  if (length(comps) == 1L && p_val != 0L) {
    h <- if (is.na(counts["H"])) 0L else counts[["H"]]
    counts["H"] <- h + p_val
    charge <- charge + p_val
    return(list(counts = counts, charge = charge))
  }
  if (length(comps) > 1L) {
    return(list(
      counts = counts,
      charge = charge,
      p_val = p_val,
      mult_main = mult_main
    ))
  }
  list(counts = counts, charge = charge)
}

#' @title Parse an adduct string such as `"[M+H]+"` or `"[M+H-H2O]+"`
#' @description Returns `list(mult, delta, charge)` or `NULL`.
#' @keywords internal
#' @noRd
parse_adduct <- function(adduct) {
  if (length(adduct) != 1L || is.na(adduct)) {
    return(NULL)
  }
  adduct <- gsub("[[:space:]]", "", adduct)
  m <- regmatches(
    adduct,
    regexec(
      "^\\[([0-9]*)M((?:[+-][0-9]*[A-Za-z0-9]+)*)\\]([0-9]*)([+-])$",
      adduct
    )
  )[[1L]]
  if (length(m) == 0L) {
    return(NULL)
  }
  mult <- if (nzchar(m[[2L]])) as.integer(m[[2L]]) else 1L
  z <- if (nzchar(m[[4L]])) as.integer(m[[4L]]) else 1L
  charge <- if (m[[5L]] == "+") z else -z
  delta <- integer(0)
  terms <- regmatches(m[[3L]], gregexpr("[+-][0-9]*[A-Za-z0-9]+", m[[3L]]))[[
    1L
  ]]
  for (tm in terms) {
    sgn <- if (startsWith(tm, "+")) 1L else -1L
    body <- substring(tm, 2L)
    k <- regmatches(body, regexpr("^[0-9]+", body))
    k <- if (length(k) == 1L) as.integer(k) else 1L
    f <- parse_formula(sub("^[0-9]+", "", body))
    if (is.null(f)) {
      return(NULL)
    }
    delta <- formula_add(delta, f * k, sgn)
  }
  list(mult = mult, delta = delta, charge = charge)
}

#' @title Derive the precursor ion formula of one spectrum
#' @description Combines a neutral (or permanently charged) structure formula
#'   with an adduct to obtain the precursor ion formula, and checks it against
#'   the observed precursor m/z. Only singly charged ions are supported.
#'   Returns `list(counts, charge)` or `NULL`.
#' @keywords internal
#' @noRd
precursor_ion_formula <- function(
  inchi = NA_character_,
  formula = NA_character_,
  adduct = NA_character_,
  precursor_mz = NA_real_,
  ppm = 10,
  dalton = 0.002
) {
  base <- NULL
  if (!is.na(formula) && nzchar(trimws(formula))) {
    f_str <- trimws(formula)
    f_charge <- 0L
    cm <- regmatches(f_str, regexec("^(.+?)([+-])([0-9]*)$", f_str))[[1L]]
    if (length(cm) == 4L) {
      mag <- if (nzchar(cm[[4L]])) as.integer(cm[[4L]]) else 1L
      f_charge <- if (cm[[3L]] == "+") mag else -mag
      f_str <- cm[[2L]]
    }
    f <- parse_formula(f_str)
    if (!is.null(f)) {
      base <- list(counts = f, charge = f_charge)
    }
  }
  if (is.null(base)) {
    base <- parse_inchi_formula(inchi)
  }
  if (is.null(base) || !is.finite(precursor_mz) || precursor_mz <= 0) {
    return(NULL)
  }
  add <- parse_adduct(adduct)
  bases <- list(base)
  if (
    !is.null(base$p_val) &&
      base$p_val != 0L &&
      !is.null(base$mult_main) &&
      base$mult_main >= 1L &&
      base$p_val %% base$mult_main == 0L
  ) {
    p_shift <- base$p_val %/% base$mult_main
    adj_counts <- base$counts
    h <- if (is.na(adj_counts["H"])) 0L else adj_counts[["H"]]
    adj_counts["H"] <- h + p_shift
    bases <- c(
      bases,
      list(list(counts = adj_counts, charge = base$charge + p_shift))
    )
  }
  options <- list()
  for (b in bases) {
    if (b$charge != 0L) {
      # Permanently charged structure: the structure itself is the ion
      options <- c(options, list(list(counts = b$counts, charge = b$charge)))
    } else if (!is.null(add)) {
      counts <- formula_add(b$counts * add$mult, add$delta)
      options <- c(options, list(list(counts = counts, charge = add$charge)))
    } else {
      h <- c(H = 1L)
      options <- c(
        options,
        list(
          list(counts = formula_add(b$counts, h), charge = 1L),
          list(counts = formula_add(b$counts, h, -1L), charge = -1L)
        )
      )
    }
  }
  for (opt in options) {
    if (abs(opt$charge) != 1L || any(opt$counts < 0L)) {
      next
    }
    theo <- formula_mass(opt$counts) - opt$charge * electron_mass_da
    if (abs(theo - precursor_mz) <= precursor_mz * ppm / 1e6 + dalton) {
      opt$mz <- theo
      return(opt)
    }
  }
  NULL
}

#' @title Enumerate non-hydrogen subformula skeletons of a precursor formula
#' @description Returns a list with an integer matrix of element counts
#'   (excluding hydrogen) and the corresponding masses.
#' @keywords internal
#' @noRd
enumerate_subformula_cores <- function(counts) {
  heavy <- counts[names(counts) != "H" & counts > 0L]
  if (length(heavy) == 0L) {
    return(list(
      cores = matrix(0L, nrow = 1L, ncol = 0L),
      masses = 0.0,
      orig_idx = 1L,
      rdbe0 = 1.0,
      nonempty = FALSE
    ))
  }
  heavy <- heavy[sort(names(heavy), method = "radix")]
  grids <- lapply(heavy, function(n) 0:n)
  combos <- as.matrix(expand.grid(grids, KEEP.OUT.ATTRS = FALSE))
  storage.mode(combos) <- "integer"
  colnames(combos) <- names(heavy)
  masses <- as.numeric(combos %*% element_masses_da[names(heavy)])
  ord <- order(masses)
  combos <- combos[ord, , drop = FALSE]
  masses <- masses[ord]
  list(
    cores = combos,
    masses = masses,
    orig_idx = ord,
    rdbe0 = unname(formula_rdbe(combos, 0L)),
    nonempty = rowSums(combos) > 0L
  )
}

#' @title Ring and double bond equivalents of formula count rows
#' @keywords internal
#' @noRd
formula_rdbe <- function(cores, h) {
  get_col <- function(el) {
    if (el %in% colnames(cores)) cores[, el] else 0L
  }
  tetra <- get_col("C") + get_col("Si")
  tri <- get_col("N") + get_col("P") + get_col("B")
  mono <- h +
    get_col("F") +
    get_col("Cl") +
    get_col("Br") +
    get_col("I") +
    get_col("Na") +
    get_col("K")
  tetra - mono / 2 + tri / 2 + 1
}

#' @title Annotate peaks with the closest subformula of the precursor ion
#' @description For each peak m/z, finds the subformula of the precursor ion
#'   (same charge sign) whose theoretical m/z lies within
#'   `mz * ppm / 1e6 + dalton`, with `RDBE >= -0.5`. Ties are broken by the
#'   smallest mass error, then by even-electron ions. Peaks matching the
#'   precursor ion itself are left unannotated.
#' @return `data.frame` with columns `peak`, `formula`, `mz_theo`,
#'   `loss_formula`, `loss_mass` (one row per annotated peak).
#' @keywords internal
#' @noRd
annotate_peak_formulas <- function(
  peak_mz,
  ion,
  ppm = 10,
  dalton = 0.002,
  enum = NULL
) {
  empty <- data.frame(
    peak = integer(0),
    formula = character(0),
    mz_theo = numeric(0),
    loss_formula = character(0),
    loss_mass = numeric(0),
    stringsAsFactors = FALSE
  )
  ok_peaks <- which(is.finite(peak_mz) & peak_mz > 0)
  if (length(ok_peaks) == 0L) {
    return(empty)
  }
  if (is.null(enum)) {
    enum <- enumerate_subformula_cores(ion$counts)
  }
  h_max <- if (is.na(ion$counts["H"])) 0L else ion$counts[["H"]]
  m_h <- element_masses_da[["H"]]
  e_shift <- -ion$charge * electron_mass_da
  prec_mass <- formula_mass(ion$counts)
  mz <- peak_mz[ok_peaks]
  tol <- mz * ppm / 1e6 + dalton
  core_mat <- enum$cores
  core_masses <- enum$masses
  orig_idx <- enum$orig_idx
  rdbe0 <- enum$rdbe0
  nonempty <- enum$nonempty
  target <- mz - e_shift
  h_span <- h_max * m_h
  pad <- search_window_pad(pmax(abs(target), tol, h_span))
  lo_vec <- findInterval(
    target - tol - h_span - pad,
    core_masses,
    left.open = TRUE
  ) +
    1L
  hi_vec <- findInterval(target + tol + pad, core_masses)
  n_mz <- length(mz)
  hit_row <- integer(n_mz)
  hit_core <- integer(n_mz)
  hit_h <- integer(n_mz)
  hit_theo <- numeric(n_mz)
  n_hit <- 0L
  for (i in seq_len(n_mz)) {
    lo <- lo_vec[i]
    hi <- hi_vec[i]
    if (hi < lo) {
      next
    }
    cand <- lo:hi
    cm <- core_masses[cand]
    h_c <- round((target[i] - cm) / m_h)
    theo_c <- h_c * m_h + cm + e_shift
    err_c <- abs(theo_c - mz[i])
    rdbe_c <- rdbe0[cand] - h_c / 2
    valid <- (nonempty[cand] | h_c > 0L) &
      h_c >= 0 &
      h_c <= h_max &
      err_c <= tol[i] &
      rdbe_c >= -0.5
    if (!any(valid)) {
      next
    }
    v_idx <- which(valid)
    v_cand <- cand[v_idx]
    v_score <- round(err_c[v_idx], 9L) + ((rdbe_c[v_idx] %% 1) == 0) * 1e-12
    min_sc <- min(v_score)
    tied <- which(v_score == min_sc)
    pick <- if (length(tied) == 1L) {
      tied
    } else {
      tied[which.min(orig_idx[v_cand[tied]])]
    }
    n_hit <- n_hit + 1L
    hit_row[n_hit] <- i
    hit_core[n_hit] <- v_cand[pick]
    hit_h[n_hit] <- as.integer(h_c[v_idx[pick]])
    hit_theo[n_hit] <- theo_c[v_idx[pick]]
  }
  if (n_hit == 0L) {
    return(empty)
  }
  rows <- hit_row[seq_len(n_hit)]
  best <- hit_core[seq_len(n_hit)]
  sel_h <- hit_h[seq_len(n_hit)]
  sel_theo <- hit_theo[seq_len(n_hit)]
  frag_counts <- cbind(
    core_mat[best, , drop = FALSE],
    H = sel_h
  )
  ion_counts <- ion$counts[colnames(frag_counts)]
  ion_counts[is.na(ion_counts)] <- 0L
  loss_counts <- -sweep(frag_counts, 2L, ion_counts, "-")
  not_prec <- rowSums(loss_counts != 0L) > 0L
  if (!any(not_prec)) {
    return(empty)
  }
  frag_counts <- frag_counts[not_prec, , drop = FALSE]
  loss_counts <- loss_counts[not_prec, , drop = FALSE]
  frag_mass <- as.numeric(
    frag_counts %*% element_masses_da[colnames(frag_counts)]
  )
  data.frame(
    peak = ok_peaks[rows[not_prec]],
    formula = format_formula_matrix(frag_counts),
    mz_theo = sel_theo[not_prec],
    loss_formula = format_formula_matrix(loss_counts),
    loss_mass = prec_mass - frag_mass,
    stringsAsFactors = FALSE
  )
}

#' @title Format each row of an element count matrix as a Hill formula
#' @keywords internal
#' @noRd
format_formula_matrix <- function(counts) {
  els <- colnames(counts)
  hill <- if ("C" %in% els) {
    c(
      intersect(c("C", "H"), els),
      sort(setdiff(els, c("C", "H")), method = "radix")
    )
  } else {
    sort(els, method = "radix")
  }
  parts <- lapply(hill, function(el) {
    n <- counts[, el]
    out <- ifelse(n == 1L, el, paste0(el, n))
    out[n <= 0L] <- ""
    out
  })
  do.call(paste0, parts)
}

#' @title Derive precursor ion formulas for all spectra
#' @keywords internal
#' @noRd
spectra_ion_formulas <- function(spectra_obj, ppm, dalton) {
  inchi <- spectra_char_var(spectra_obj, c("INCHI", "inchi", "InChI"))
  formula <- spectra_char_var(
    spectra_obj,
    c("FORMULA", "formula", "MOLECULAR_FORMULA")
  )
  adduct <- spectra_char_var(
    spectra_obj,
    c("ADDUCT", "adduct", "PRECURSOR_TYPE", "PRECURSORTYPE", "precursorType")
  )
  prec <- as.numeric(Spectra::precursorMz(spectra_obj))
  lapply(seq_along(prec), function(i) {
    precursor_ion_formula(
      inchi = inchi[[i]],
      formula = formula[[i]],
      adduct = adduct[[i]],
      precursor_mz = prec[[i]],
      ppm = ppm,
      dalton = dalton
    )
  })
}

#' @title Discover formula-annotated fragment and neutral-loss candidates
#' @description Annotates every peak of every spectrum with a subformula of its
#'   precursor ion and returns candidate tokens built from theoretical masses
#'   (`<mz_theo>_frag`, `<loss_mass>_nl`, rounded to `decimals`) present in at
#'   least `n_spec_min` spectra and whose summed relative intensity exceeds
#'   `zero_val`. Peaks are filtered relative to each raw spectrum's base peak
#'   (`>= intensity_min`), as in evaluation. Unexplained peaks are discarded.
#'   A token is labeled with its own formula, followed by the other formulas
#'   assigned to peaks within its match window `dalton + value * ppm / 1e6`,
#'   which the emitted condition cannot tell apart.
#' @return `list(ions, formulas, n_annotated)` where `formulas` is a named
#'   character vector mapping tokens to formula labels.
#' @keywords internal
#' @noRd
discover_formula_ions <- function(
  spectra_obj,
  decimals,
  intensity_min,
  n_spec_min,
  zero_val,
  formula_ppm,
  formula_dalton,
  dalton = formula_dalton,
  ppm = formula_ppm
) {
  ions <- spectra_ion_formulas(spectra_obj, formula_ppm, formula_dalton)
  pks <- Spectra::peaksData(spectra_obj)
  prec <- as.numeric(Spectra::precursorMz(spectra_obj))
  tok <- vector("list", length(pks))
  n_tok <- 0L
  n_annot <- 0L
  enum_cache <- new.env(parent = emptyenv())
  for (i in seq_along(pks)) {
    ion <- ions[[i]]
    x <- pks[[i]]
    if (is.null(ion) || nrow(x) == 0L) {
      next
    }
    fin <- is.finite(x[, 1L]) & is.finite(x[, 2L])
    if (!any(fin)) {
      next
    }
    max_int <- max(x[fin, 2L])
    if (max_int <= 0) {
      next
    }
    rel <- relative_intensity_pct(x[, 2L], max_int)
    # The base peak always passes, so `keep` is never empty here
    keep <- fin & rel >= intensity_min & x[, 2L] > 0
    cnt <- ion$counts[ion$counts > 0L & names(ion$counts) != "H"]
    cnt_names <- sort(names(cnt), method = "radix")
    cache_key <- paste0(
      "core:",
      paste(cnt_names, cnt[cnt_names], sep = "=", collapse = ";")
    )
    enum <- enum_cache[[cache_key]]
    if (is.null(enum)) {
      enum <- enumerate_subformula_cores(ion$counts)
      enum_cache[[cache_key]] <- enum
    }
    ann <- annotate_peak_formulas(
      x[keep, 1L],
      ion,
      ppm = formula_ppm,
      dalton = formula_dalton,
      enum = enum
    )
    if (nrow(ann) == 0L) {
      next
    }
    n_annot <- n_annot + 1L
    rel_k <- rel[keep][ann$peak]
    mz_k <- x[keep, 1L][ann$peak]
    frag_r <- round(ann$mz_theo, decimals)
    nl_r <- round(ann$loss_mass, decimals)
    r_vals <- c(frag_r, nl_r)
    ok_r <- is.finite(r_vals) & r_vals > 0
    if (!any(ok_r)) {
      next
    }
    n_tok <- n_tok + 1L
    u_r <- unique(r_vals[ok_r])
    u_fmt <- fmt_num(u_r)
    r_fmt <- u_fmt[match(r_vals[ok_r], u_r)]
    n_f <- length(frag_r)
    ok_idx <- which(ok_r)
    is_f_ok <- ok_idx <= n_f
    tok_strs <- paste0(r_fmt, ifelse(is_f_ok, "_frag", "_nl"))
    lbl_all <- c(
      paste0("[", ann$formula, "]", if (ion$charge > 0L) "+" else "-"),
      paste0("-", ann$loss_formula)
    )
    rel_all <- c(rel_k, rel_k)
    mz_all <- c(mz_k, mz_k)
    obs_all <- c(mz_k, prec[[i]] - mz_k)
    prec_all <- c(rep(NA_real_, n_f), rep(prec[[i]], n_f))
    tok[[n_tok]] <- data.frame(
      spec = i,
      token = tok_strs,
      label = lbl_all[ok_idx],
      rel = rel_all[ok_idx],
      mz = mz_all[ok_idx],
      observed = obs_all[ok_idx],
      prec = prec_all[ok_idx],
      stringsAsFactors = FALSE
    )
  }
  empty <- list(
    ions = character(0),
    formulas = stats::setNames(character(0), character(0)),
    n_annotated = n_annot
  )
  if (n_tok == 0L) {
    return(empty)
  }
  tab <- do.call(rbind, tok[seq_len(n_tok)])
  per_spec <- unique(tab[, c("spec", "token")])
  n_spec <- table(per_spec$token)
  int_sum <- tapply(tab$rel, tab$token, sum)
  keep_tok <- names(n_spec)[
    n_spec >= n_spec_min & int_sum[names(n_spec)] > zero_val
  ]
  if (length(keep_tok) == 0L) {
    return(empty)
  }
  keep_tok <- sort(keep_tok, method = "radix")
  list(
    ions = keep_tok,
    formulas = window_formula_labels(keep_tok, tab, dalton, ppm),
    n_annotated = n_annot
  )
}

#' @title Label ion tokens with the formulas of the peaks they match
#' @param tokens Character vector of `_frag` / `_nl` tokens.
#' @param tab Annotated peaks: `token`, `label`, `mz`, `observed`, and `prec`.
#' @return Named character vector; formulas of one token are joined with `"/"`,
#'   those the token was computed from first.
#' @keywords internal
#' @noRd
window_formula_labels <- function(tokens, tab, dalton, ppm) {
  tab <- tab[order(tab$observed), ]
  own <- split(tab$label, tab$token)
  tab_frag <- is_frag_ion(tab$token)
  by_type <- list(frag = tab[tab_frag, ], nl = tab[!tab_frag, ])
  is_frag <- is_frag_ion(tokens)
  value <- as.numeric(strip_ion_suffix(tokens, is_frag))
  tol <- mz_tolerance(value, dalton, ppm)
  labels <- vapply(
    seq_along(tokens),
    function(j) {
      peaks <- by_type[[if (is_frag[[j]]) "frag" else "nl"]]
      max_prec <- if (!is_frag[[j]] && nrow(peaks) > 0L) {
        max(abs(peaks$prec))
      } else {
        0
      }
      pad <- search_window_pad(max(tol[[j]], abs(value[[j]]), max_prec))
      lo <- findInterval(
        value[[j]] - tol[[j]] - pad,
        peaks$observed,
        left.open = TRUE
      ) +
        1L
      hi <- findInterval(value[[j]] + tol[[j]] + pad, peaks$observed)
      matched <- character(0)
      if (hi >= lo) {
        idx <- lo:hi
        ok <- if (is_frag[[j]]) {
          abs(peaks$observed[idx] - value[[j]]) <= tol[[j]]
        } else {
          tmz <- peaks$prec[idx] - value[[j]]
          tmz > 0 & abs(peaks$mz[idx] - tmz) <= tol[[j]]
        }
        matched <- peaks$label[idx[ok]]
      }
      paste(
        unique(c(
          sort(own[[tokens[[j]]]], method = "radix"),
          sort(matched, method = "radix")
        )),
        collapse = "/"
      )
    },
    character(1L)
  )
  stats::setNames(labels, tokens)
}

#' @title Translate an ion expression into its formula labels
#' @description Replaces each `_frag` / `_nl` token of a canonical expression
#'   (`" & "` within clauses, `" | "` between clauses) with its formula label.
#' @keywords internal
#' @noRd
expression_formulas <- function(expr, formulas) {
  vapply(
    expr,
    function(e) {
      if (is.na(e) || !nzchar(e)) {
        return(NA_character_)
      }
      clauses <- strsplit(e, " | ", fixed = TRUE)[[1L]]
      out <- vapply(
        clauses,
        function(cl) {
          toks <- strsplit(cl, " & ", fixed = TRUE)[[1L]]
          lab <- formulas[toks]
          lab[is.na(lab)] <- toks[is.na(lab)]
          paste(lab, collapse = " & ")
        },
        character(1L)
      )
      paste(out, collapse = " | ")
    },
    character(1L),
    USE.NAMES = FALSE
  )
}
