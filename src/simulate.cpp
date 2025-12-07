import perc;

#include <print>
#include <cstdlib>
#include <string>
#include <map>
#include <fstream>
#include <ranges>
using namespace std;

static void usage()
{
	println("USAGE: simulate <grid_pts> <np>");
	println("    <grid_pts>: number of grid points, i.e. enter n for an n x n grid");
	println("    <np>: number of points between 0 and 1 to sample the probability");
	exit(EXIT_FAILURE);
}

int main(int argc, char *argv[])
{
	if (argc != 3)
		usage();

	int grid_pts = stoi(argv[1]);
	int np = stoi(argv[2]);

    //vector<double> p(np);
	// vector<double> s(np);
	const int n_sample = 50;

	SimResult res{};
	map<double, double> probs{};
	map<double, double> cluster_size{};
	int iter = 1;
	for (double _p=0.0; _p<1.0; _p += (1.0/np), iter++)
	{
		println("Iter {}/{}", iter,np);
		double p_cumulative = 0.0;
		double s = 0.0;
		for (int i=0; i<n_sample; ++i)
		{
			res = simulate(grid_pts, _p);
			p_cumulative += res.found_cluster ? 1.0 : 0.0;
			s += res.cluster_size;
		}
		p_cumulative /= static_cast<double>(n_sample);
		s /= static_cast<double>(n_sample);
		probs[_p] = p_cumulative;
		cluster_size[_p] = s;
	}

	ofstream outfile{"data.dat"};
	for (auto [p_map, s_map] : ranges::views::zip(probs, cluster_size))
	{
		auto [p, p_cumulative] = p_map;
		auto [_, s] = s_map;
		outfile << p << ' ' << p_cumulative << ' ' << s << '\n';
	}
}
