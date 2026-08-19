#include <thread>

#define R_NO_REMAP
#include <R.h>
#include <Rdefines.h>

extern "C" {

SEXP detectCoresCpp() {
  SEXP result;
  PROTECT(result = NEW_INTEGER(1));
  INTEGER(result)[0] = std::thread::hardware_concurrency();
  UNPROTECT(1);
  return result;
}

}
