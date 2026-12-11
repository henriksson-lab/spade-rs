#include <nlopt/nlopt.h>

nlopt_opt spades_nlopt_create_nelder_mead(unsigned dimension)
{
    return nlopt_create(NLOPT_LN_NELDERMEAD, dimension);
}
