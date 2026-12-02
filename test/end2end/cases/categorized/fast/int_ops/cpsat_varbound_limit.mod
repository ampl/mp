# A finite bound beyond the CP-SAT domain limit 4e18: x <= 1e19 is
# reduced to x <= 4e18, so the reported optimum 4e18 is not the
# model's. The warning "VARBOUND_LIMIT" says so.

var x integer >= 0, <= 1e19;

maximize Total: x;
