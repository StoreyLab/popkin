# the original popkin tests are all for recovering precomputed values
# here we test random genotype data

# first round: no missingness
n <- 100
m <- 1000
X <- matrix( rbinom( n*m, 2, 0.5 ), m, n )

test_that( "popkin_A works on random data without missingness", {
    # expected values
    A_exp <- crossprod( X-1 ) / m - 1
    M_exp <- matrix( m, n, n )
    
    # test function now!
    expect_silent( obj <- popkin_A( X ) )
    expect_equal( obj$A, A_exp )
    expect_equal( obj$M, M_exp )
})

test_that( "popkin_A MOR works on random data without missingness", {
    # expected values
    # need MAFs
    p <- rowMeans( X ) / 2
    # exclude fixed loci explicitly
    # (this is a list of loci to keep)
    indexes <- 0 < p & p < 1
    p <- p[ indexes ]
    Xnf <- X[ indexes, ] # nf = non-fixed
    mnf <- nrow( Xnf )
    # normalize data now
    # to be extra different from implementation, explicitly normalize and sum A over loci
    A_exp <- matrix( 0, n, n )
    M_exp <- matrix( mnf, n, n )
    for ( i in 1 : mnf ) {
        xi <- Xnf[ i, ]
        pi <- p[ i ]
        A_exp <- A_exp + ( tcrossprod( xi - 1 ) - 1 ) / ( pi * ( 1 - pi ) )
    }
    # final normalization
    A_exp <- A_exp / mnf
    
    # test function now!
    expect_silent( obj <- popkin_A( X, mean_of_ratios = TRUE ) )
    expect_equal( obj$A, A_exp )
    expect_equal( obj$M, M_exp )
})

# now add missingness
p_miss <- 0.1
X[ sample( n*m, n*m*p_miss ) ] <- NA

test_that( "popkin_A works on random data with missingness", {
    # expected values
    M_exp <- crossprod( !is.na( X ) )
    # modify copy of X, not original!
    X_tmp <- X - 1
    X_tmp[ is.na( X_tmp ) ] <- 0
    A_exp <- crossprod( X_tmp ) / M_exp - 1

    # test function now!
    expect_silent( obj <- popkin_A( X ) )
    expect_equal( obj$A, A_exp )
    expect_equal( obj$M, M_exp )
})

test_that( "popkin_A MOR works on random data with missingness", {
    # expected values
    # need MAFs
    p <- rowMeans( X, na.rm = TRUE ) / 2
    # exclude fixed loci explicitly
    # (this is a list of loci to keep)
    indexes <- 0 < p & p < 1
    p <- p[ indexes ]
    Xnf <- X[ indexes, ] # nf = non-fixed
    mnf <- nrow( Xnf )
    # use non-fixed loci only!
    M_exp <- crossprod( !is.na( Xnf ) )
    # normalize data now
    # to be extra different from implementation, explicitly normalize and sum A over loci
    A_exp <- matrix( 0, n, n )
    for ( i in 1 : mnf ) {
        pi <- p[ i ]
        xi <- Xnf[ i, ] - 1
        Mi <- tcrossprod( !is.na( xi ) ) # subtract ones only for loci counted!
        xi[ is.na( xi ) ] <- 0
        A_exp <- A_exp + ( tcrossprod( xi ) - Mi ) / ( pi * ( 1 - pi ) )
    }
    # final normalization
    A_exp <- A_exp / M_exp
    
    # test function now!
    expect_silent( obj <- popkin_A( X, mean_of_ratios = TRUE ) )
    expect_equal( obj$A, A_exp )
    expect_equal( obj$M, M_exp )
})

test_that( "popkin and popkin_A drop all-missing loci consistently", {
    set.seed( 1 )
    X_base <- matrix( sample( 0:2, 50 * 4, replace = TRUE ), nrow = 50 )

    # all-NA locus with a fixed locus in the same chunk (issue #8)
    X_both <- X_base
    X_both[ 1, ] <- NA
    X_both[ 2, ] <- 0
    for ( mor in c( FALSE, TRUE ) ) {
        expect_silent( phi_both <- popkin( X_both, mean_of_ratios = mor ) )
        expect_silent( phi_drop <- popkin( X_both[ -1, ], mean_of_ratios = mor ) )
        expect_identical( phi_both, phi_drop )
        expect_false( anyNA( phi_both ) )
    }

    # all-NA locus without any fixed locus in the chunk (issue #6)
    X_no_fixed <- X_base[ rowMeans( X_base ) > 0 & rowMeans( X_base ) < 2, ]
    X_na_only <- rbind( NA, X_no_fixed )
    for ( mor in c( FALSE, TRUE ) ) {
        expect_silent( res_na <- popkin_A( X_na_only, mean_of_ratios = mor ) )
        expect_silent( res_clean <- popkin_A( X_no_fixed, mean_of_ratios = mor ) )
        expect_identical( res_na, res_clean )
    }

    # chunk collapsing to 1 or 0 kept rows (drop = FALSE and all-dropped chunk)
    X_one_kept <- matrix(
        c(
            NA, NA, NA, NA,
            0, 0, 0, 0,
            0, 1, 2, 1
        ),
        nrow = 3,
        byrow = TRUE
    )
    X_one_clean <- X_one_kept[ 3, , drop = FALSE ]
    for ( mor in c( FALSE, TRUE ) ) {
        expect_identical(
            popkin_A( X_one_kept, mean_of_ratios = mor ),
            popkin_A( X_one_clean, mean_of_ratios = mor )
        )
        expect_equal(
            popkin_A( X_one_kept, mean_of_ratios = mor, m_chunk_max = 1 ),
            popkin_A( X_one_clean, mean_of_ratios = mor, m_chunk_max = 1 )
        )
        expect_equal(
            popkin( t( X_one_kept ), loci_on_cols = TRUE, mean_of_ratios = mor ),
            popkin( t( X_one_clean ), loci_on_cols = TRUE, mean_of_ratios = mor )
        )
    }
})
