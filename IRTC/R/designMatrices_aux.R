## File Name: designMatrices_aux.R
## File Version: 9.105

#############################################################
print.designMatrices <- function( x, ... ){
    BB <- x$flatB
    colnames(BB) <- paste("B_", colnames(BB), sep="")
    out <- cbind( x$flatA, BB )

    NAs <- apply( x$flatA, 1, function(fA) all(is.na(fA)) )
    out <- out[!NAs, ]

    print(out)
    invisible( out )
  }


rownames.design <- function(X){
  Y <- apply(X, 2, as.numeric )
  Y <- sapply(1:ncol(Y), function(vv)
    paste( colnames(Y)[vv], add.lead(Y[,vv], ceiling(log( max(as.numeric(Y[,vv])), 10)) ), sep="" )
  )

  rownames(X) <- apply(Y, 1, paste, collapse="-")
  return(X)
}

rownames.design2 <- function(X){
  Y <- apply(X, 2, as.numeric )
  Y <- sapply(1:ncol(Y), function(vv)
    # paste( colnames(Y)[vv], add.lead(Y[,vv], ceiling(log( max(as.numeric(Y[,vv])), 10)) ), sep="" )
    paste( colnames(Y)[vv], add.lead(Y[,vv], 1), sep="" )
  )

  rownames(X) <- apply(Y, 1, paste, collapse="-")
  return(X)
}


# partial credit model
.A.PCM2 <- function( resp, Kitem=NULL, constraint="cases", Q=NULL ){
  if ( is.null(Kitem) ){
    Kitem <- apply( resp, 2, max, na.rm=T ) + 1
  }
  maxK <- max(Kitem)
  I <- ncol(resp)
  Nxsi <- sum(Kitem) - I
  A <- array( 0, dim=c( I, maxK, Nxsi ) )
  vv <- 1
  for (ii in 1:I){
    A[ ii, 2:Kitem[ii], vv ] <- - ( 2:Kitem[ii] - 1 )
    if ( Kitem[ii] < maxK ){
      A[ ii, ( Kitem[ii] + 1 ):maxK, ] <- NA
    }
    vv <- vv+1
  }
  for (ii in 1:I){
    if ( Kitem[ii] > 2 ){
      for (kk in 2:(Kitem[ii] - 1) ){
        A[ ii, kk:(Kitem[ii]-1), vv ] <- - 1
        vv <- vv + 1
      }
    }
  }
  dimnames(A)[[1]] <- colnames(resp)
  vars <- colnames(resp)
  # constraints
  unidim <- TRUE
  if ( ! is.null(Q) ){
    unidim <- ncol(Q)==1
                }
  if ( constraint=="items" ){
     if ( unidim ){
        I <- ncol(resp)
        x1 <- matrix( - A[I,,I], nrow=dim(A)[2], ncol=I-1, byrow=FALSE )
        A[ I,, seq(1,I-1) ] <- x1
        A <- A[,,-I]
        vars <- vars[ - I ]
                    }
     if (!unidim){
          rem.pars <- NULL
            D <- ncol(Q)
            for (dd in 1:D){
                ind.dd <- which( Q[,dd] !=0 )
                I <- ind.dd[ length(ind.dd) ]
                x1 <- matrix( - A[I,,I], nrow=dim(A)[2], ncol=length(ind.dd)-1, byrow=FALSE )
                A[ I,, ind.dd[ - length(ind.dd) ] ] <- x1

                rem.pars <- c(rem.pars, I )
                        }
        vars <- vars[ - rem.pars ]
        A <- A[,, - rem.pars ]
                    }
                    }
  vars <- c(vars, unlist( sapply( (1:I)[Kitem>2], FUN=function(ii){
    paste0( colnames(resp)[ii], "_step", 1:(Kitem[ii] - 2) ) } )    ) )
  dimnames(A)[[3]] <- vars
  return(A)
}
#############################################################



####################################################
# dispersion model
