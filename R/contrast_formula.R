
formula_to_str <- \(f) Reduce(paste, deparse1(f))

split_formula <- \(f) {
    stopifnot(inherits(f, "formula"))
    lhs <- f[[2]]
    rhs <- f[[3]]
    stopifnot(length(lhs) == 1)

    if (length(rhs) == 1) {
        effs <- rhs
        layout <- NULL
    } else if (length(rhs) == 3) {
        if (rhs[[1]] == as.name("|")) {
            effs <- rhs[[2]]
            layout <- all.vars(rhs[[3]])
        } else {
            effs <- rhs
            layout <- all.vars(rhs)
        }
    } else {
        stop("Invalid formula.")
    }

    list(
        samples = formula_to_str(lhs),
        effects = effs,
        layout = layout,
        env = environment(f)
    )
}

parse_simple <- \(eff) {
    stopifnot(is.call(eff))
    args <- as.list(eff)[-1]
    l <- length(args)
    stopifnot(l %in% c(1, 2))
    within <- if (l == 2) all.vars(args[[2]]) else NULL
    f0 <- stats::as.formula(paste0("~", formula_to_str(args[[1]])))
    fs <- attr(stats::terms(f0), "factors") |> colnames() |> lapply(parse_normal)
    for (k in seq_along(fs)) fs[[k]]$within <- within
    fs
}

parse_normal <- \(effname) {
    main <- str2lang(effname) |> all.vars()
    stopifnot(length(main) >= 1)
    list(
        main = main,
        within = character()
    )
}

parse_effects <- \(effs) {
    f0 <- stats::as.formula(paste0("~", formula_to_str(effs))) |> stats::terms()
    fs <- attr(f0, "factors")
    if (length(fs) > 0) {
        rn <- rownames(fs)
        b <- startsWith(rn, "simple(")
        simple <- lapply(rn[b], str2lang) |> lapply(parse_simple)
        cn <- colnames(fs)
        normal <- lapply(cn[!startsWith(cn, "simple(")], parse_normal)
        res <- append(normal, unlist(simple, FALSE))
    } else {
        res <- list()
    }
    if (attr(f0, "intercept") == 0) {
        res <- append(res, list(list(main = character(), within = character())))
    }
    stopifnot(length(res) > 0)
    res
}

parse_formula <- \(f, data) {
    sf <- split_formula(f)
    effs <- parse_effects(sf$effects)
    layout <- unique(c(sf$layout, unlist(effs)))
    df <- stats::model.frame(
        stats::as.formula(
            paste0(sf$samples, "~", paste0(layout, collapse = "+")),
            env = sf$env
        ),
        data, na.action = stats::na.fail, drop.unused.levels = TRUE
    )
    stopifnot(ncol(df) > 1)
    stopifnot("All variables specified in the formula must be factors." = sapply(df, is.factor))
    for (k in seq_along(effs)) {
        if (is.null(effs[[k]]$within)) {
            within <- setdiff(layout, effs[[k]]$main)
            if (length(within) > 0) effs[[k]]$within <- within
        }
    }
    effs <- effs[sapply(effs, \(e) !is.null(e$within))]

    lvls <- sapply(1 + seq_len(ncol(df) - 1), \(k) length(levels(df[, k])))
    names(lvls) <- layout

    list(
        sampledf = df,
        effects = effs,
        fac.lvls = lvls
    )
}

get_Lmat_from_effect <- \(effect, fac.lvls) {
    main <- effect$main
    within <- effect$within
    if (length(main) == 0 && length(within) == 0) return(oneway_mat(fac.lvls))
    n <- names(fac.lvls)
    bm <- sapply(n, \(n) n %in% main)
    bw <- sapply(n, \(n) n %in% within)
    stopifnot(!(bm & bw))
    interaction_mat(bm, fac.lvls, bw)
}

get_Lmat_from_effects <- \(effects, fac.lvls) {
    lapply(effects, get_Lmat_from_effect, fac.lvls) |>
        combine_interaction_mats()
}

samplemat_from_df <- \(df) {
    groups <- split(df, f = asplit(df[, 1 + seq_len(ncol(df) - 1)] |> unname(), 2), lex.order = TRUE)
    N <- length(levels(df[, 1]))
    do.call(rbind, lapply(groups, \(x) tabulate(x[, 1], N)))
}

extract_from_formula <- \(f, data) {
    res <- parse_formula(f, data)
    list(
        L         = get_Lmat_from_effects(res$effects, res$fac.lvls),
        samplemat = samplemat_from_df(res$sampledf),
        fac.lvls  = res$fac.lvls
    )
}
