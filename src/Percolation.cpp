module;
#include <random>
#include <vector>
#include <print>
#include <ranges>
#include <numeric>
#include <algorithm>
#include <set>
#include <map>
#include <fstream>
#include <functional>

#include <gsl/gsl_fit.h>
#include <gsl/gsl_interp.h>
module perc;

using uint = unsigned;

SimResult simulate(int n, double p)
{
	static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> dis(0.0, 1.0);
	static auto rand_double = bind(dis, gen);

	// create the info for all the sites
	// the outer edges will be vacant, the center starting as occupied,
	// and everything else is undefined
	std::vector<std::vector<Site>> sites(n, std::vector<Site>(n, UNDEFINED));
	int total_count = 0; // count for points set as occupied or vacant
	int occupied = 0;

	for (int i=0; i<n; ++i)
	{
		sites[0][i] = VACANT;
		sites[i][0] = VACANT;
		sites[n-1][i] = VACANT;
		sites[i][n-1] = VACANT;
		
		total_count += 4;
	}
	sites[n/2][n/2] = OCCUPIED;
	++total_count;
	++occupied;

	// create a list that will keep track of the undefined adjacent sites
	// that will be successively analyzed
	const int PD = n*n; // shortcut for size of this list; TODO: make this 4*n
	std::vector<UndefinedList> undefined_list(PD);

	// this list starts out with the four nearest neighbors to the center
	undefined_list[0] = {n/2+1, n/2};
	undefined_list[1] = {n/2, n/2+1};
	undefined_list[2] = {n/2-1, n/2};
	undefined_list[3] = {n/2, n/2-1};
	int undef_count = 4; // count for undefined array

	// initialization is done, we now start the main loop
	int i = 0, j = 0; // indices of proposed adjacent point

	bool found_left = false;
	bool found_top = false;
	bool found_right = false;
	bool found_bottom = false;

	// this is the main method that calculates if a proposed point
	// should be occupied or not
	auto calc = [&] (int i, int j) -> bool
	{
		// if it's already occupied or vacant we don't care
		if (sites[i][j] != UNDEFINED)
			return false;

		double r = rand_double();
		++total_count;
	    
		if (r < p)
		{
			sites[i][j] = OCCUPIED;
			++occupied;
			bool found_cluster = false;

			// test if this point is on the edge
			// which is technically 1 away from the edge
			// since we are fixing the actual edge to VACANT
			// as a way to end it
			if (i == 1)
			    found_bottom = true;
			else if (i == n-2)
			    found_top = true;
			else if (j == 1)
			    found_left = true;
			else if (j == n-2)
			    found_right = true;
		    if ((found_bottom && found_top) || (found_left && found_right))
				found_cluster = true;

			if (sites[i][j+1] == UNDEFINED)
			{
				undefined_list[undef_count%PD].x = i;
				undefined_list[undef_count%PD].y = j+1;
				++undef_count;
			}
			if (sites[i][j-1] == UNDEFINED)
			{
				undefined_list[undef_count%PD].x = i;
				undefined_list[undef_count%PD].y = j-1;
				++undef_count;
			}
			if (sites[i+1][j] == UNDEFINED)
			{
				undefined_list[undef_count%PD].x = i+1;
				undefined_list[undef_count%PD].y = j;
				++undef_count;
			}
			if (sites[i-1][j] == UNDEFINED)
			{
				undefined_list[undef_count%PD].x = i-1;
				undefined_list[undef_count%PD].y = j;
				++undef_count;
			}
			return found_cluster;
		}
		else
		{
			sites[i][j] = VACANT;
			return false;
		}
	};

	int prev_count = 0;
	bool found_cluster = false;
	while(true)
	{
		for (int k=0; k<undef_count; ++k)
		{
			i = undefined_list[k%PD].x;
			j = undefined_list[k%PD].y;
			found_cluster |= calc(i, j);
		}

		// if the entire iteration yielded no more undefined sites,
		// we can end it
		if (prev_count == total_count)
			break;
		prev_count = total_count;
	}

	return {found_cluster, total_count, occupied, sites, undefined_list};
}


CalcResult calc_pc(int lmin, int lmax, int sim_count)
{
	// int avg_count = 10;
	double log_lmin = std::log10(lmin);
	double log_lmax = std::log10(lmax);
	// int dl = (lmax-lmin)/sim_count;
	double dlogl = (log_lmax - log_lmin)/sim_count;
	std::map<int, double> pc_accum{};

	int iter = 1;
	for (double log_l=log_lmin; log_l<log_lmax; log_l+=dlogl, ++iter)
	{
		double l = std::pow(10, log_l);
		std::println("Iteration {:0>2}: L = {:4}/{:4}", iter, l, lmax);
		
		std::vector<double> P{};
		std::vector<double> p{};
		const static int num_runs = 200;

		// this will define a set of p values to test for a percolating cluster
		// they are more densely packed around p_c
		std::array<std::tuple<double, double, int>, 3> p_bins{
			std::make_tuple(0.55, 0.585, 6),
			std::make_tuple(0.585, 0.605, 20),
			std::make_tuple(0.605, 0.64, 6)
		};
		for (auto [min, max, n] : p_bins)
		{
			double _dl = (max-min)/static_cast<double>(n);
			for (double _l=min; _l<max; _l+=_dl)
				p.emplace_back(_l);
		}

		
		for (double _p : p)
		{
			SimResult res{};
			int percolating_count = 0;
			for (uint i=0; i<num_runs; ++i)
			{
				res = simulate(l, _p);
				if (res.found_cluster)
					++percolating_count;
			}
			P.emplace_back(static_cast<double>(percolating_count)/num_runs);
		}

		// removes duplicates and sorts
		std::map<double, double> p_map{};
		for (uint i=0; i<P.size(); ++i)
			p_map[P[i]] = p[i];

		// turn back into arrays
		std::vector<double> p_uniq{};
		std::vector<double> P_uniq{};
		for (auto [_P, _p] : p_map)
		{
			P_uniq.emplace_back(_P);
			p_uniq.emplace_back(_p);
		}

		int const n = P_uniq.size();
		double const* X_data = P_uniq.data();
		double const* y_data = p_uniq.data();

		gsl_interp_accel *accel = gsl_interp_accel_alloc();
		gsl_interp *interp = gsl_interp_alloc(gsl_interp_linear, n);

		gsl_interp_init(interp, X_data, y_data, n);
		double res = gsl_interp_eval(interp, X_data, y_data, 0.5, accel);
		std::println("  calculated p_c={}", res);
		
	    pc_accum[l] = res;

		gsl_interp_accel_free(accel);
		gsl_interp_free(interp);
	}

	return {pc_accum};
}


CalcResult calc_pc2(int, int, int)
{
    int T = 500;
	static std::random_device dev{};
	static std::mt19937 mt{dev()};
	static std::uniform_real_distribution<double> dist(0.0, 1.0);

	std::map<int, double> pc_accum{};
	const double logl_min = std::log10(64);
	const double logl_max = std::log10(1500);
	const int sim_count = 30;
	const double dlogl = (logl_max - logl_min)/static_cast<double>(sim_count);
	// std::vector<int> L_values{32, 48, 72, 108, 162, 243, 364, 546, 819, 1228, 1842};
	std::vector<int> L_values{};
	for (double _logl=logl_min; _logl<logl_max; _logl+=dlogl)
		L_values.emplace_back(std::floor(std::pow(10, _logl)));
	
	
	
	int iter = 0;
	for (int l : L_values)
	{
		++iter;
		const int N = l*l;
		std::println("Iteration {:0>2}: L = {:4}", iter, l);

		std::vector<double> p{};
		std::vector<int> n_c{};
		
		if (l<500)
			T = 1000;
		else
			T = 250;
		
		for (int t=0; t<T; ++t)
		{
		    std::vector<int> sites(N);
			std::vector<short> occupied(N, 0.0);
			std::ranges::iota(sites, 0);
			std::ranges::shuffle(sites, mt);

			UnionFind uf{N+2};
			const int top_idx = N;
			const int bottom_idx = N+1;

			for (int k=0; k<N; ++k)
			{
			    // index = x + L*y = i + l*j
				
				int v = sites[k];
				occupied[v] = 1;
				int i = v%l;
				int j = v/l;

				if (i>0)
				{
					int w = (i-1) + l*j;
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}
				if (i<l-1)
				{
					int w = (i+1) + l*j;
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}
				if (j>0)
				{
					int w = i + l*(j-1);
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}
				if (j<l-1)
				{
					int w = i + l*(j+1);
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}

				if (j == 0)
					uf.unite(v, top_idx);
				if (j == l-1)
					uf.unite(v, bottom_idx);

				if (uf.find(top_idx) == uf.find(bottom_idx))
					n_c.emplace_back(k);
				
			} // k loop
		} // T loop

	    double p_c = std::accumulate(p.begin(), p.end(), 0.0) / static_cast<double>(p.size());
		pc_accum[l] = p_c;
	}

	return {pc_accum};
}


std::map<int, std::pair<double,double>> calc_pc_main()
{
	static std::random_device dev{};
	static std::mt19937 mt{dev()};
	static std::uniform_real_distribution<double> dist(0.0, 1.0);

	const double logl_min = 1;
	const double logl_max = std::log10(200);
	const int sim_count = 150;
	const double dlogl = (logl_max - logl_min)/sim_count;
	std::vector<int> _L_values{};
	for (double _logl=logl_min; _logl<logl_max; _logl+=dlogl)
		_L_values.emplace_back(std::floor(std::pow(10, _logl)));
	_L_values.emplace_back(25);
	_L_values.emplace_back(75);
	_L_values.emplace_back(150);
	_L_values.emplace_back(200);
	std::set<double> L_values_uniq{};
	L_values_uniq.insert_range(_L_values);
	std::vector<int> L_values{L_values_uniq.begin(), L_values_uniq.end()};
	std::println("L values: {}", L_values);

	std::map<int, std::pair<double,double>> all_data{};

	std::vector<double> chosen_vals{25, 75, 150, 200};
	std::map<int, std::pair<std::vector<double>,std::vector<double>>> example_pps{};
	
	int iter = 1;
	for (int l : L_values)
	{
		const int N = l*l;
		std::println("Iteration {:0>2}/{:0>2}: L = {:4}", iter++, L_values.size(), l);

		std::vector<int> nc{};
		

		int T = 2000;
		
		std::vector<double> Rn(N, 0.0);
		std::vector<double> p_runs(T, 0.0);
		for (int t=0; t<T; ++t)
		{
		    std::vector<int> sites(N);
			std::vector<short> occupied(N, 0.0);
			std::ranges::iota(sites, 0);
			std::ranges::shuffle(sites, mt);

			UnionFind uf{N+2};
			const int top_idx = N;
			const int bottom_idx = N+1;

			bool found_k = false;

			for (int k=0; k<N; ++k)
			{
			    // index = x + L*y = i + l*j
				
				int v = sites[k];
				occupied[v] = 1;
				int i = v%l;
				int j = v/l;

				if (i>0)
				{
					int w = (i-1) + l*j;
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}
				if (i<l-1)
				{
					int w = (i+1) + l*j;
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}
				if (j>0)
				{
					int w = i + l*(j-1);
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}
				if (j<l-1)
				{
					int w = i + l*(j+1);
				    if (occupied[w] == 1)
						uf.unite(v, w);
				}

				if (j == 0)
					uf.unite(v, top_idx);
				if (j == l-1)
					uf.unite(v, bottom_idx);

				if (uf.find(top_idx) == uf.find(bottom_idx))
				{
					if (!found_k)
					{
						found_k = true;
						p_runs[t] = static_cast<double>(k+1)/static_cast<double>(N);
					}
					Rn[k] += 1.0;
				}
			} // k loop
		} // T loop

		// std::println("{}", p_runs);

		auto boot_res = bootstrap_se_mean_cpp(p_runs);
		// std::println("mean: {}", boot_res.mean);
		// std::println("se:   {}", boot_res.se);
		// std::println("ci_l: {}", boot_res.ci_low);
		// std::println("ci_h: {}", boot_res.ci_high);
		std::vector<double> Rk(N), p(N);
		for (int k=0; k<N; ++k)
		{
			double x{};
			for (int t=0; t<T; ++t)
			{
				if (k>=(p_runs[t]*N))
					x += 1.0;
			}
			x /= static_cast<double>(T);
			Rk[k] = x;
			p[k] = static_cast<double>(k) / static_cast<double>(N);
		}

		std::vector<double> Rk_uniq{}, p_uniq{};
		for (uint k=0; k<Rk.size()-1; ++k)
		{
			if (Rk[k] < Rk[k+1])
			{
				Rk_uniq.emplace_back(Rk[k]);
				p_uniq.emplace_back(p[k]);
			}
		}

		
		if (std::ranges::find(chosen_vals, l) != chosen_vals.end())
			example_pps[l] = std::make_pair(p, Rk);
		

		// try and grab the 20 points around P = 0.5
		int pos = std::lower_bound(Rk_uniq.begin(), Rk_uniq.end(), 0.5) - Rk_uniq.begin();

		gsl_interp *interp = gsl_interp_alloc(gsl_interp_linear, 20);
		gsl_interp_accel *accel = gsl_interp_accel_alloc();
		
		gsl_interp_init(interp, Rk_uniq.data() + pos-10, p_uniq.data() + pos-10, 20);
		double pc = gsl_interp_eval(interp, Rk_uniq.data() + pos-10, p_uniq.data() + pos-10, 0.5, accel);
		all_data[l] = std::make_pair(pc, boot_res.se);

		gsl_interp_free(interp);
		gsl_interp_accel_free(accel);
	}

    for (int _l : chosen_vals)
	{
		std::string filename = std::format("example_pps_{}.dat", _l);
		std::ofstream outfile{filename};
		auto const& [p, P] = example_pps[_l];
		for (auto const [_p, _P] : std::ranges::views::zip(p, P))
			std::println(outfile, "{} {}", _p, _P);
	}
	
	return {all_data};
}

CalcResult calc_pc_main_orig()
{
	static std::random_device dev{};
	static std::mt19937 mt{dev()};
	static std::uniform_real_distribution<double> dist(0.0, 1.0);

	const double logl_min = std::log10(32);
	const double logl_max = std::log10(500);
	const int sim_count = 200;
	const double dlogl = (logl_max - logl_min)/sim_count;
	std::vector<int> L_values{};
	for (double _logl=logl_min; _logl<logl_max; _logl+=dlogl)
		L_values.emplace_back(std::floor(std::pow(10, _logl)));
	std::println("L values: {}", L_values);

	std::map<int, double> pc_accum{};
	for (int l : L_values)
	{
		double pc_total{};
		for (int t=0; t<50; ++t)
		{
			double pc = 0.59;
			double dp = 0.00025;
			SimResult res = simulate(l, pc);
			while (!res.found_cluster)
			{
				pc += dp;
				res = simulate(l, pc);
			}
			pc_total += pc;
		}

		pc_total /= 50.0;
		pc_accum[l] = pc_total;
	}

	for (auto const [l, p] : pc_accum)
		std::println("  {} ==> {}", l, p);

	return {pc_accum};
}

GammaResult find_s(int l)
{
	double const pc        = 0.59274;
    int    const sim_count = 200;
	
    double const log_pmpc_min = std::log10(1e-2);
    double const log_pmpc_max = std::log10(1e-1);
    double const d_log_pmpc   = std::abs(log_pmpc_max-log_pmpc_min)/50;
	
	std::vector<double> pgrid;
	for (double log_pmpc=log_pmpc_min; log_pmpc<log_pmpc_max; log_pmpc+=d_log_pmpc)
		pgrid.emplace_back(pc-std::pow(10,log_pmpc));

	std::map<double, double> vals{};

	int iter = 1;
	for (double p : pgrid)
	{
		std::println("Iteration {}/{}: {}/{}", iter++, pgrid.size(), p, pc-std::pow(10,log_pmpc_max));
		SimResult res{};
		double cluster_size = 0.0;
		for (int i=0; i<sim_count; ++i)
		{
			res = simulate(l, p);
			if (res.found_cluster)
			{
				--i;
				continue;
			}
			cluster_size += res.cluster_size;
		}
		cluster_size /= sim_count*l*l;
		vals[p] = cluster_size;

		std::println("    Found cluster size s={}", cluster_size);
	}

	std::ofstream outstream{"gamma.dat"};
	std::vector<double> X{}, y{};
	for (auto const [p, s] : vals)
	{
		X.emplace_back(std::log10(std::abs(p-pc)));
		y.emplace_back(std::log10(s));

		std::println(outstream, "{} {}", X.back(), y.back());
	}

	int const n = X.size();

	double c0{}, c1{}, cov00{}, cov01{}, cov11{}, chisq{};
	gsl_fit_linear(X.data(), 1, y.data(), 1, n, &c0, &c1, &cov00, &cov01, &cov11, &chisq);

	std::println("Estimated fit:");
	std::println("    c0 = {}", c0);
	std::println("    c1 = {}", c1);
	std::println("Covariance matrix:");
	std::println("    [{} {} {} {}]", cov00, cov01, cov01, cov11);
	std::println("Chisq: {}", chisq);

	std::println("\n------------------------------");
	std::println("Calculated gamma = -c1 = {} +/- {} (compared to exact 43/18 = {})", -c1, std::sqrt(cov11), 43.0/18.0);

	return {vals, -1.0/c1};
}



std::vector<double> construct_rn(std::vector<int> const& nc, int N)
{
	std::vector<uint> counts(N+2, 0);
	for (int v : nc)
	{
		int idx = v;
		if (idx < 0)
			idx = 0;
		if (idx > N+1)
			idx = N+1;
		counts[idx]++;
	}

	uint total = nc.size();
	std::vector<double> Rn(N+1, 0.0);

	uint cum = 0;
	for (int n=0; n<=N; ++n)
	{
		cum += counts[n];
		Rn[n] = static_cast<double>(cum)/static_cast<double>(total);
	}

	return Rn;
}

double rp(std::vector<double> const& Rn, double p)
{
	const int N = static_cast<int>(Rn.size()) - 1;

	if (p <= 0.0)
		return Rn[0];
	if (p >= 1.0)
		return Rn[N];

	const double q = 1.0-p;
	double w = std::pow(q, N);
	double R = w*Rn[0];

	const double ratio = p/q;

	for (int n=0; n<N; ++n)
	{
		w *= static_cast<double>(N-n)/static_cast<double>(n+1) * ratio;
		R += w*Rn[n+1];
	}

	return R;
}

std::vector<double> Rgrid(
	std::vector<double> const& Rn,
	std::vector<double> const& pgrid)
{
	std::vector<double> res(pgrid.size());
	for (uint i=0; i<pgrid.size(); ++i)
		res[i] = rp(Rn, pgrid[i]);
	return res;
}

double calc_pc3(
	std::vector<double> const& pgrid,
	std::vector<double> const& Rgrid,
	double target)
{
	const uint M = pgrid.size();
	if (M < 2)
	{
		std::println("calc_pc3(): Grid too small");
		std::exit(69);
	}

	for (uint i=1; i<M; ++i)
	{
		if ((Rgrid[i-1] <= target && Rgrid[i] >= target))
		{
			double x0 = pgrid[i-1];
			double x1 = pgrid[i];
			double y0 = Rgrid[i-1];
			double y1 = Rgrid[i];
			double t = (target-y0)/(y1-y0);
			return x0 + t*(x1-x0);
		}
	}

	return pgrid.back();
}



BootstrapResult bootstrap_se_mean_cpp(std::vector<double> const& p_runs, int B)
{
	std::mt19937_64 rng{(std::random_device{})()};
	std::uniform_int_distribution<> iid(0, p_runs.size()-1);

	std::vector<double> boot_means{};
	boot_means.reserve(B);

	size_t const T = p_runs.size();
	for (int b=0; b<B; ++b)
	{
		double s = 0.0;
		for (size_t t=0; t<T; ++t)
		{
			size_t idx = iid(rng);
			s += p_runs[idx];
		}
		boot_means.emplace_back(s / static_cast<double>(T));
	}

	double mean = std::accumulate(boot_means.begin(), boot_means.end(), 0.0) / static_cast<double>(boot_means.size());
	double var = 0.0;
	for (double v : boot_means)
		var += (v-mean)*(v-mean);
	var /= static_cast<double>(boot_means.size() - 1);
	double se = std::sqrt(var);

	std::ranges::sort(boot_means);
	double ci_low = boot_means[static_cast<size_t>(0.025*B)];
	double ci_high = boot_means[static_cast<size_t>(0.975*B)];

	return {mean, se, ci_low, ci_high};
}


