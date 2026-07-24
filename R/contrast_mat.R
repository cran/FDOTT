
mean_mat <- \(n, within = FALSE) {
    if (within) diag(n) else matrix(1 / n, 1, n)
}

centering_mat <- \(n) {
    diag(n) - matrix(1 / n, n, n)
}

oneway_mat <- \(fac.lvls) {
    K <- prod(fac.lvls)
    L <- onewayMatrix(K)
    attr(L, "effect") <- "="
    attr(L, "scaling") <- K^2
    L
}

interaction_mat <- \(cmb, fac.lvls, within) {
    stopifnot(any(cmb), length(cmb) == length(fac.lvls))
    L <- matrix(1, 1, 1)
    for (i in seq_along(cmb)) {
        P <- if (cmb[i]) centering_mat(fac.lvls[i]) else mean_mat(fac.lvls[i], within[i])
        L <- kronecker(L, P)
    }
    attr(L, "effect") <- interaction_str(cmb, names(fac.lvls), within)
    attr(L, "scaling") <- nrow(L)
    L
}

interaction_str <- \(cmb, fac.name, within) {
    iname <- paste0(fac.name[cmb], collapse = ":")
    if (any(within)) {
        iname <- paste0(iname, "|", paste0(fac.name[within], collapse = ":"))
    }
    iname
}

bool_combinations <- \(n) {
    cmbs <- do.call(expand.grid, replicate(n, c(TRUE, FALSE), FALSE)) |> as.matrix() |> unname()
    rs <- rowSums(cmbs)[-nrow(cmbs)]
    ors <- order(rs, decreasing = TRUE)
    cmbs <- cmbs[ors, , drop = FALSE]
    rs <- rs[ors]
    for (s in seq_len(n)) {
        i <- which(s == rs)
        cmbs[i, ] <- cmbs[rev(i), , drop = FALSE]
    }
    cmbs
}

interaction_contrast_mat <- \(fac.lvls) {
    if (length(fac.lvls) == 1) {
        oneway_mat(fac.lvls)
    } else {
        cmbs <- bool_combinations(length(fac.lvls))
        within <- logical(length(fac.lvls))
        lapply(seq_len(nrow(cmbs)), \(i) interaction_mat(cmbs[i, ], fac.lvls, within))
    }
}

simple_interaction_contrast_mat <- \(fac.lvls) {
    cmbs <- bool_combinations(length(fac.lvls))[-1, , drop = FALSE]
    lapply(seq_len(nrow(cmbs)), \(i) interaction_mat(cmbs[i, ], fac.lvls, !cmbs[i, ]))
}

get_Lmat0 <- \(H0, fac.lvls, m) {
    if (is.matrix(H0)) {
        L <- H0
        stopifnot(
            is_num_mat(L),
            all.equal(rowSums(L), rep(0, nrow(L)), check.names = FALSE)
        )
        if (is.null(attr(L, "effect"))) {
            attr(L, "effect") <- paste0("effect", m)
        } else {
            stopifnot(is_str_scalar(attr(L, "effect")))
        }
        if (is.null(attr(L, "scaling"))) {
            attr(L, "scaling") <- nrow(L)
        } else {
            s <- attr(L, "scaling")
            stopifnot(
                is_num_scalar(s),
                s > 0
            )
        }
        L
    } else if (is.list(H0)) {
        stopifnot(any(length(H0) == c(2, 3)))
        idx <- H0[[2]]
        idx2 <- unlist(H0[3])
        H0 <- H0[[1]]
        stopifnot(
            is_str_scalar(H0),
            is_idx(idx),
            is.null(idx2) || is_idx(idx2)
        )
        if (!(H0 %in% c(":", "|"))) {
            if (H0 == "*") {
                stop("Please use ':' to specify an interaction effect.")
            }
            stop(paste0("Unknown null hypothesis '", H0, "'."))
        }
        cmb <- logical(length(fac.lvls))
        cmb[idx] <- TRUE
        within <- logical(length(fac.lvls))
        if (H0 == "|") {
            if (is.null(idx2)) idx2 <- seq_along(fac.lvls)[-idx]
            within[idx2] <- TRUE
        } else {
            stopifnot(is.null(idx2))
        }
        interaction_mat(cmb, fac.lvls, within)
    } else {
        stopifnot(is_str_scalar(H0))
        switch(H0,
            "*" = interaction_contrast_mat(fac.lvls),
            "|" = simple_interaction_contrast_mat(fac.lvls),
            "=" = oneway_mat(fac.lvls),
            stop(paste0("Unknown null hypothesis '", H0, "'."))
        )
    }
}

combine_interaction_mats <- \(Ls) {
    L <- do.call(rbind, Ls)
    attr(L, "effect") <- sapply(Ls, attr, "effect")
    attr(L, "size") <- sapply(Ls, nrow)
    attr(L, "scaling") <- sapply(Ls, attr, "scaling")
    L
}

get_Lmat <- \(H0, fac.lvls) {
    stopifnot(any(fac.lvls > 1))
    if (!is.list(H0) || (length(H0) %in% c(2, 3) && any(is.numeric(H0[[2]])))) {
        H0 <- list(H0)
    }
    Ls <- lapply(seq_along(H0), \(m) get_Lmat0(H0[[m]], fac.lvls, m)) |> rrapply(how = "flatten")
    combine_interaction_mats(Ls)
}
