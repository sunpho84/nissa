# SYNOPSIS
#
#   AX_MPI_CUDA_SUPPORT_PROBE
#   AX_CUDA_AWARE_MPI([DEFAULT],[ACTION-IF-ENABLED],[ACTION-IF-DISABLED])
#
# DESCRIPTION
#
#   AX_MPI_CUDA_SUPPORT_PROBE compiles against the MPI headers, which must
#   already be reachable with the current compiler and flags, and sets the
#   cached variable ax_cv_mpi_cuda_support to:
#
#     yes      the headers define MPIX_CUDA_AWARE_SUPPORT to a nonzero value
#     no       the headers define MPIX_CUDA_AWARE_SUPPORT to zero
#     unknown  the headers do not define it
#
#   Open MPI records its CUDA build in mpi-ext.h. Other implementations
#   typically decide at run time, for example through environment variables,
#   so "unknown" is expected there. Nothing is run, so the probe also works
#   on login nodes and when cross-compiling.
#
#   AX_CUDA_AWARE_MPI adds --enable-cuda-aware-mpi[=yes|no|auto]. DEFAULT is
#   used when the option is not given and defaults to auto. The resolved
#   choice, yes or no, is left in enable_cuda_aware_mpi:
#
#     auto  takes the probe result, assuming yes when it is unknown, with
#           a warning that support should be checked at run time
#     yes   fails if the probe reports no
#     no    skips the probe
#
#   Then ACTION-IF-ENABLED or ACTION-IF-DISABLED is run.

AC_DEFUN([AX_MPI_CUDA_SUPPORT_PROBE], [
AC_CACHE_CHECK([whether the MPI headers report cuda support],[ax_cv_mpi_cuda_support],[
	AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <mpi.h>
#if defined(__has_include)
# if __has_include(<mpi-ext.h>)
#  include <mpi-ext.h>
# endif
#endif
#if !defined(MPIX_CUDA_AWARE_SUPPORT) || !MPIX_CUDA_AWARE_SUPPORT
# error "MPI headers do not report cuda support"
#endif]],[])],
		[ax_cv_mpi_cuda_support="yes"],
		[AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[#include <mpi.h>
#if defined(__has_include)
# if __has_include(<mpi-ext.h>)
#  include <mpi-ext.h>
# endif
#endif
#ifndef MPIX_CUDA_AWARE_SUPPORT
# error "MPI headers do not record cuda support"
#endif]],[])],
			[ax_cv_mpi_cuda_support="no"],
			[ax_cv_mpi_cuda_support="unknown"])])
])
])

AC_DEFUN([AX_CUDA_AWARE_MPI], [
AC_ARG_ENABLE([cuda-aware-mpi],
	[AS_HELP_STRING([--enable-cuda-aware-mpi@<:@=yes|no|auto@:>@],[Pass device buffers to MPI (auto: ask the MPI headers)])],
	[enable_cuda_aware_mpi="${enableval}"],
	[enable_cuda_aware_mpi="m4_default([$1],[auto])"])

case "$enable_cuda_aware_mpi" in
	yes|no|auto) ;;
	*) AC_MSG_ERROR([--enable-cuda-aware-mpi accepts yes, no or auto, not "$enable_cuda_aware_mpi"]) ;;
esac

if test "$enable_cuda_aware_mpi" != "no"
then
	AX_MPI_CUDA_SUPPORT_PROBE
	case "$enable_cuda_aware_mpi:$ax_cv_mpi_cuda_support" in
		auto:yes)
			enable_cuda_aware_mpi="yes" ;;
		auto:no)
			enable_cuda_aware_mpi="no" ;;
		auto:*)
			enable_cuda_aware_mpi="yes"
			AC_MSG_WARN([Cannot tell from the MPI headers whether MPI is cuda-aware: assuming yes, check support at run time]) ;;
		yes:no)
			AC_MSG_ERROR([MPI was built without cuda support: configure with --disable-cuda-aware-mpi]) ;;
	esac
fi

AC_MSG_CHECKING([whether to pass device buffers to MPI])
AC_MSG_RESULT([$enable_cuda_aware_mpi])
AS_IF([test "$enable_cuda_aware_mpi" = "yes"],[$2],[$3])
])
