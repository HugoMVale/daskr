/* Smoke test of the benchmark build: links daskr, the original DASKR (F77) and SUNDIALS
 * IDA.
 * It does not solve anything; it checks that the three libraries are linked and usable.
 */
#include <stdio.h>
#include <stdlib.h>

#include <daskr/daskr.h>
#include <ida/ida.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_types.h>

/* Original DASKR (Fortran 77). Only its address is taken: it is never called here. */
extern void ddaskr_(void);

int main(void)
{
   SUNContext sunctx = NULL;
   void *ida_mem = NULL;
   int status = 0;

   printf("daskr ABI version: %d (header: %d)\n", daskr_abi_version(), DASKR_ABI_VERSION);
   /* Through a volatile pointer, so that the compiler does not fold the test away */
   void (*volatile f77_addr)(void) = ddaskr_;
   printf("ddaskr_ address: %s\n", f77_addr != NULL ? "non-NULL" : "NULL");

   if (SUNContext_Create(SUN_COMM_NULL, &sunctx) != SUN_SUCCESS)
   {
      fprintf(stderr, "SUNContext_Create failed\n");
      return EXIT_FAILURE;
   }
   ida_mem = IDACreate(sunctx);
   if (ida_mem == NULL)
   {
      fprintf(stderr, "IDACreate failed\n");
      status = 1;
   }
   else
   {
      printf("IDA memory created: non-NULL\n");
   }
   IDAFree(&ida_mem);
   SUNContext_Free(&sunctx);

   printf("%s\n", status == 0 ? "smoke: OK" : "smoke: FAILED");
   return status == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
