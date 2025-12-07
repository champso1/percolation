import perc;

#include <string_view>
#include <map>
#include <filesystem>
#include <print>
#include <ranges>
#include <cstdlib>
#include <fstream>
#include <algorithm>

#include <gsl/gsl_fit.h>

void fix(std::string_view filename)
{
	static double c0 = -6.607892;
	static double c1 = -2.294271;
	static double gamma_real = -43./18.;
	std::map<double,double> vals{};
	std::vector<double> p{}, s{}, fit{}, actual{};
	std::filesystem::path filepath{filename};
	if (!std::filesystem::exists(filepath))
	{
		std::println("Failed to find file '{}'", filepath.string());
		std::exit(69);
	}

	std::ifstream infilestream{filepath};
	{
		double _p{}, _s{}, _fit{};
		while (infilestream >> _p >> _s >> _fit)
		{
			p.emplace_back(_p);
			s.emplace_back(_s);
			fit.emplace_back(_fit);
			actual.emplace_back(c0 + gamma_real*_p);
		}
	}
	infilestream.close();

	std::ofstream outfilestream{filepath};
	for (auto const [_p, _s, _fit, _actual] : std::ranges::views::zip(p, s, fit, actual))
		std::println(outfilestream, "{} {} {} {}", _p, _s, _fit, _actual);
}

void fit()
{
	std::vector<double> P{};
	std::vector<double> S{};
	std::ifstream instream{"gamma.dat"};
	
	{
		double s{}, p{};
		while (instream >> p >> s)
		{
			P.emplace_back(p);
			S.emplace_back(s);
		}
	}

	// already been fixed
	std::ranges::transform(P, P.begin(), [](const double p) -> double { return std::log(std::abs(p-0.59275)); });
	std::ranges::transform(S, S.begin(), [](const double s) -> double { return std::log(s); });

	const double n = P.size();
	double c0{}, c1{}, cov00{}, cov01{}, cov11{}, chisq{};
	gsl_fit_linear(P.data(), 1, S.data(), 1, n, &c0, &c1, &cov00, &cov01, &cov11, &chisq);

	std::println("Estimated fit:");
	std::println("    c0 = {}", c0);
	std::println("    c1 = {}", c1);
	std::println("Covariance matrix:");
	std::println("    [{} {} {} {}]", cov00, cov01, cov01, cov11);
	std::println("Chisq: {}", chisq);

	std::println("\n------------------------------");
	std::println("Calculated gamma = -c1 = {} (compared to exact 43/18 = {})", -1./c1, 43.0/18.0);

	std::exit(0);
}


int main(int argc, char *argv[])
{
	if (argc != 2)
		find_s(1000);
	else
	{
		std::string_view fart{argv[1]};
		fix(fart);
	}
}
