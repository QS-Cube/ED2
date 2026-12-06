#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.69])
AC_INIT([QS3-ED2], [1.0.0],[qsss.inquiry{at}gmail.com])
AC_CONFIG_SRCDIR([source/main.f90])
AC_CONFIG_HEADERS([config.h])
AM_INIT_AUTOMAKE([foreign])

# Checks for compilers
AC_PROG_CC

FCFLAGS_PRESERVE=$FCFLAGS
AC_LANG(Fortran)
AC_PROG_FC(ifx ifort gfortran)
FCFLAGS=$FCFLAGS_PRESERVE

## FCFLAGS:
case "$FC" in
  gfortran*)
    test -n "$FCFLAGS" || FCFLAGS="-fopenmp -Ofast"
    ;;
  ifort|*/ifort)
    test -n "$FCFLAGS" || FCFLAGS="-O3 -ipo -no-prec-div -fp-model fast=2 -xHost -parallel -qopenmp"
    ;;
  ifx|*/ifx)
    # Conservative, portable FP defaults for the current Intel LLVM compiler.
    test -n "$FCFLAGS" || FCFLAGS="-O2 -qopenmp -fp-model precise"
    ;;
esac

## Integer ABI: large raw-basis labels are explicitly INTEGER(int64), whereas
## site/reduced indices and the linked BLAS/LAPACK interface remain LP64.
AC_FC_SRCEXT([f90])
AC_MSG_CHECKING([for the supported 32-bit default INTEGER model])
AC_COMPILE_IFELSE([AC_LANG_SOURCE([[
program check_ed2_integer_model
  use iso_fortran_env, only: int32, int64
  implicit none
  integer, parameter :: supported = 1 / merge(1, 0, kind(0) == int32)
  integer(int64) :: basis_rank
  basis_rank = int(huge(0_int32), int64) + 1_int64
  if (supported /= 1 .or. basis_rank <= 0_int64) stop 1
end program check_ed2_integer_model
]])], [AC_MSG_RESULT([yes])], [
  AC_MSG_RESULT([no])
  AC_MSG_ERROR([ED2 uses explicit 64-bit raw basis ranks and 32-bit LP64 library indices.
Remove global INTEGER promotion options such as -i8 or -fdefault-integer-8.
They are unnecessary for large raw basis ranks and incompatible with this LP64 build.])
])

## LAPACK / BLAS
AC_ARG_WITH(lapack,[AS_HELP_STRING([--with-lapack=ARG],[LAPACK library.
                                     ARG must be one of
                                     lapack (default),
                                     mkl (Intel MKL).])])

case "$with_lapack" in
  lapack | yes | "")
    BLAS_FOUND=no

    AC_CHECK_LIB(openblas, dsymv,
      [AC_MSG_NOTICE([BLAS... found in -lopenblas])
       BLAS_LIBS="-lopenblas"
       BLAS_FOUND=yes],
      [AC_CHECK_LIB(blas, dsymv,
        [AC_MSG_NOTICE([BLAS... found in -lblas])
         BLAS_LIBS="-lblas"
         BLAS_FOUND=yes],
        [AC_CHECK_LIB(f77blas, dsymv,
          [AC_MSG_NOTICE([BLAS... found in -lf77blas])
           BLAS_LIBS="-lf77blas"
           BLAS_FOUND=yes],
          [BLAS_FOUND=no])])])

    # MKL fallback only for an Intel compiler when explicitly available.
    if test "x$BLAS_FOUND" = "xno"; then
      case "$FC" in
        ifort|*/ifort)
          AC_MSG_NOTICE([BLAS... falling back to Intel MKL (-qmkl=parallel)])
          LIBS="$LIBS -qmkl=parallel"
          BLAS_FOUND=yes
          BLAS_LIBS=""
          ;;
        ifx|*/ifx)
          AC_MSG_NOTICE([BLAS... falling back to Intel LP64 sequential MKL (-qmkl=sequential)])
          LIBS="$LIBS -qmkl=sequential"
          BLAS_FOUND=yes
          BLAS_LIBS=""
          ;;
      esac
    fi

    if test "x$BLAS_FOUND" = "xno"; then
      AC_MSG_ERROR([BLAS library not found.
Try loading a BLAS module or re-run configure with explicit LIBS/LDFLAGS.])
    fi

    # LAPACK
    LAPACK_FOUND=no
    AC_CHECK_LIB(lapack, dsyevx,
      [AC_MSG_NOTICE([LAPACK... found in -llapack])
       LAPACK_LIBS="-llapack"
       LAPACK_FOUND=yes],
      [LAPACK_FOUND=no])

    # Assume MKL provides LAPACK if a tested MKL linking option is active
    if test "x$LAPACK_FOUND" = "xno" && echo "$LIBS" | grep -q -- '-qmkl='; then
      AC_MSG_NOTICE([LAPACK... assuming MKL provides LAPACK via -qmkl])
      LAPACK_FOUND=yes
      LAPACK_LIBS=""
    fi

    if test "x$LAPACK_FOUND" = "xno"; then
      AC_MSG_ERROR([LAPACK library not found.
Try loading a LAPACK module or re-run configure with explicit LIBS/LDFLAGS.])
    fi

    LIBS="$LAPACK_LIBS $BLAS_LIBS $LIBS"
    ;;
  mkl)
    case "$FC" in
      ifort|*/ifort)
        AC_MSG_NOTICE([Using Intel MKL via -qmkl=parallel])
        LIBS="$LIBS -qmkl=parallel"
        ;;
      ifx|*/ifx)
        AC_MSG_NOTICE([Using Intel LP64 sequential MKL via -qmkl=sequential])
        LIBS="$LIBS -qmkl=sequential"
        ;;
      *)
        AC_MSG_ERROR([--with-lapack=mkl requires Intel ifort or ifx compiler])
        ;;
    esac
    ;;
  *)
    AC_MSG_ERROR([Unknown LAPACK option: $with_lapack])
    ;;
esac

AC_CONFIG_FILES([
  Makefile
  source/Makefile
  tests/Makefile
  script_chain/Makefile
  script_cubic/Makefile
  script_cubic_sp_HB/Makefile
  script_honeycomb/Makefile
  script_j1j2_chain/Makefile
  script_kagome/Makefile
  script_mixed_spin_chain/Makefile
  script_square/Makefile
  script_triangular/Makefile
])

AC_OUTPUT
