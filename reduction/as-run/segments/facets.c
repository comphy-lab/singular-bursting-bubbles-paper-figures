/* Write the interface facets of a dump as Basilisk itself reconstructs them. facets DUMP OUT */
#include "grid/quadtree.h"
#include "run.h"
#include "fractions.h"
scalar f[];
int main (int argc, char * argv[])
{
  f.refine = f.prolongation = fraction_refine;
  if (!restore (argv[1], {f})) return 1;
  boundary ({f});
  FILE * fp = fopen (argv[2], "w");
  output_facets (f, fp);
  fclose (fp);
}
