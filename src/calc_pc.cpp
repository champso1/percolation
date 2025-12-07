import perc;

#include <print>
#include <limits>
#include <fstream>
#include <map>
#include <cstdlib>
#include <string>
#include <filesystem>
using namespace std;
namespace fs = filesystem;

#include <gsl/gsl_fit.h>
#include <gsl/gsl_multifit_nlinear.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_blas.h>

static void usage()
{
	println("USAGE: --------------------");
	println("calc_pc [file]");
	println("    - file: specify a .dat file to read output from. If not provided, does a calculation.");
	
	exit(EXIT_FAILURE);
}

void calc();
void read(char const*);

struct Data final
{
	size_t n;
	double *L;
	double *y;
};
int residual_f(gsl_vector const* x, void *data, gsl_vector *f);
int residual_df(gsl_vector const* x, void *data, gsl_matrix *J);
void callback_fn(size_t iter, void *params, gsl_multifit_nlinear_workspace const* w);

int main(int argc, char *argv[])
{
	if (argc > 2)
		usage();
	else if (argc == 1)
		calc();
	else
		read(argv[1]);
}


void calc()
{
	println("Calculating from scratch...");
	
	auto res = calc_pc_main();

	ofstream outfile{"all_data.dat"};
	for (auto const& [l, _t] : res)
	{
		auto const [p, se] = _t;
		println(outfile, "{} {} {}", l, p, se);
	}
}

void read(char const* argv)
{
	println("Reading from '{}'...", argv);
	
    string filename{argv};
	fs::path filepath{filename};
	if (!fs::exists(filepath))
	{
		println("file '{}' does not exist.", filepath.string());
		exit(EXIT_FAILURE);
	}
	map<int, std::pair<double,double>> pc_accum{};
	ifstream datafile{filepath};
	{
		double _l, _p, _w{};
		datafile.ignore(numeric_limits<streamsize>::max(), '\n');
		while (datafile >> _l >> _p >> _w)
			pc_accum.emplace(_l, std::make_pair(_p, _w));
	}

	vector<double> L{}, P{}, W{};
	for (auto const& [l, _t] : pc_accum)
	{
		auto const [p, w] = _t;
		L.emplace_back(l);
		P.emplace_back(p);
		W.emplace_back(1.0/(w*w));
	}
	
	{
		gsl_multifit_nlinear_type const* T = gsl_multifit_nlinear_trust;
		gsl_multifit_nlinear_workspace *w = nullptr;
		gsl_multifit_nlinear_fdf fdf{};
		gsl_multifit_nlinear_parameters fdf_params = gsl_multifit_nlinear_default_parameters();
		size_t const n = L.size();
		size_t const p = 3;

		gsl_vector *f = nullptr;
		gsl_matrix *J = nullptr;
		gsl_matrix *covar = gsl_matrix_alloc(p, p);
		Data d{n, L.data(), P.data()};
		double x_init[3]{0.59, 0.005, 0.74};
		gsl_vector_view x = gsl_vector_view_array(x_init, p);
		gsl_vector_view wts = gsl_vector_view_array(W.data(), W.size());
		double chisq{}, chisq0{};
		int status{}, info{};

		double const xtol = 1.0e-8;
		double const gtol = 1.0e-8;
		double const ftol = 0.0;

		fdf.f = residual_f;
		fdf.df = residual_df;
		fdf.fvv = nullptr;
		fdf.n = n;
		fdf.p = p;
		fdf.params = reinterpret_cast<void*>(&d);

		w = gsl_multifit_nlinear_alloc(T, &fdf_params, n, p);
		gsl_multifit_nlinear_winit(&x.vector, &wts.vector, &fdf, w);
		f = gsl_multifit_nlinear_residual(w);
		gsl_blas_ddot(f, f, &chisq0);

		status = gsl_multifit_nlinear_driver(100, xtol, gtol, ftol, &callback_fn, nullptr, &info, w);

		J = gsl_multifit_nlinear_jac(w);
		gsl_multifit_nlinear_covar(J, 0.0, covar);
		gsl_blas_ddot(f, f, &chisq);

#define FIT(i) gsl_vector_get(w->x, i)
#define ERR(i) std::sqrt(gsl_matrix_get(covar, i, i))

		std::println("summary from method '{}/{}'",
			gsl_multifit_nlinear_name(w),
			gsl_multifit_nlinear_trs_name(w));
		std::println("number of iterations: {}",
			gsl_multifit_nlinear_niter(w));
		std::println("function evaluations: {}", fdf.nevalf);
		std::println("Jacobian evaluations: {}", fdf.nevaldf);
		std::println("reason for stopping: {}",
			(info == 1) ? "small step size" : "small gradient");
		std::println("initial |f(x)| = {}", sqrt(chisq0));
		std::println("final   |f(x)| = {}", sqrt(chisq));
		
		{
			double dof = n-p;
			gsl_matrix_scale(covar, chisq/dof);
		    
			std::println("chisq/dof = {}", chisq / dof);

			std::println("pc   = {} +/- {}", FIT(0), ERR(0));
			std::println("A    = {} +/- {}", FIT(1), ERR(1));
			std::println("beta = {} +/- {}", FIT(2), ERR(2));
		}

		std::println("status = {}\n", gsl_strerror (status));
		
		gsl_matrix_free(covar);
		gsl_multifit_nlinear_free(w);
	}
	
}



int residual_f(gsl_vector const* x, void *_data, gsl_vector *f)
{
	Data data = *reinterpret_cast<Data*>(_data);
	size_t n = data.n;
    double *L = data.L;
    double *y = data.y;

	double pc = gsl_vector_get(x, 0);
	double A = gsl_vector_get(x, 1);
	double beta = gsl_vector_get(x, 2);

	for (size_t i=0; i<n; ++i)
	{
		double Yi = pc + A*std::pow(L[i], -beta);
		gsl_vector_set(f, i, Yi-y[i]);
	}

	return GSL_SUCCESS;
}

int residual_df(gsl_vector const* x, void *_data, gsl_matrix *J)
{
	Data data = *reinterpret_cast<Data*>(_data);
	size_t n = data.n;
    double *L = data.L;

	double A = gsl_vector_get(x, 1);
	double beta = gsl_vector_get(x, 2);

	for (size_t i=0; i<n; ++i)
	{
		double log_fac = std::pow(L[i], -beta);
		gsl_matrix_set(J, i, 0, 1);
		gsl_matrix_set(J, i, 1, log_fac);
		gsl_matrix_set(J, i, 2, -A*log_fac*std::log(L[i]));
	}
	
	return GSL_SUCCESS;
}



void callback_fn(size_t iter, void *params, gsl_multifit_nlinear_workspace const* w)
{
	(void)(params);
	
	gsl_vector *f = gsl_multifit_nlinear_residual(w);
	gsl_vector *x = gsl_multifit_nlinear_position(w);
	double rcond;

	/* compute reciprocal condition number of J(x) */
	gsl_multifit_nlinear_rcond(&rcond, w);

	fprintf(stderr, "iter %2zu: A = %.4f, lambda = %.4f, b = %.4f, cond(J) = %8.4f, |f(x)| = %.4f\n",
		iter,
		gsl_vector_get(x, 0),
		gsl_vector_get(x, 1),
		gsl_vector_get(x, 2),
		1.0 / rcond,
		gsl_blas_dnrm2(f));
}
