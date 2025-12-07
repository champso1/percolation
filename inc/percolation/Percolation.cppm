module;
#include <vector>
#include <map>
export module perc;

export struct Site final
{
	enum State : unsigned char
	{
		_UNDEFINED = 0,
		_VACANT,
		_OCCUPIED
	};
	
	State state = _UNDEFINED;

	Site() = default;
	Site(State s) : state{s} {}
	Site(Site const& other) : state{other.state} {}
	Site(Site && other) : state{other.state} {}
    
	inline void operator=(Site const& other)
	{
		state = other.state;
	}

	inline bool operator==(Site const& other)
	{
		return (state == other.state);
	}

	inline bool operator!=(Site const& other)
	{
	    return !(*this==other);
	}
};

export
{
    Site UNDEFINED{Site::_UNDEFINED};
    Site VACANT{Site::_VACANT};
    Site OCCUPIED{Site::_OCCUPIED};
};

export struct UndefinedList final
{
	int x = 0, y = 0;
};

export struct SimResult final
{
	bool found_cluster;
	int iterations_taken;
	int cluster_size;
	std::vector<std::vector<Site>> sites;
	std::vector<UndefinedList> undefined_list;
};


export SimResult simulate(int n, double p);

export struct CalcResult final
{
	std::map<int, double> p;
};
export CalcResult calc_pc(int lmin, int lmax, int sim_count);
export CalcResult calc_pc2(int lmin, int lmax, int sim_count);


export struct UnionFind final
{
	int _n;
	std::vector<int> _parent{};
	std::vector<int> _rank{};

	explicit UnionFind(int n)
		: _n(n), _parent(n), _rank(n, 0)
	{
		for (int i=0; i<n; ++i)
			_parent[i] = i;
	}

	int find(int x)
	{
		if (_parent[x] != x)
			_parent[x] = find(_parent[x]);
		return _parent[x];
	}

	void unite(int x, int y)
	{
		int rx = find(x);
		int ry = find(y);
		if (rx == ry)
			return;

		if (_rank[rx] < _rank[ry])
		{
			_parent[rx] = ry;
		}
		else if (_rank[rx] > _rank[ry])
		{
			_parent[ry] = rx;
		}
		else
		{
			_parent[ry] = rx;
			++_rank[rx];
		}
	}
};


export std::vector<double> construct_rn(std::vector<int> const& nc, int N);

export double rp(std::vector<double> const& Rn, double p);
export std::vector<double> Rgrid(
	std::vector<double> const& Rn,
	std::vector<double> const& pgrid);
export double calc_pc3(
	std::vector<double> const& pgrid,
	std::vector<double> const& Rgrid,
	double target = 0.5);


export struct BootstrapResult final
{
	double mean, se, ci_low, ci_high;
};
export BootstrapResult bootstrap_se_mean_cpp(
	std::vector<double> const& p_runs, int B=2000);

export std::map<int, std::pair<double,double>> calc_pc_main();
export CalcResult calc_pc_main2();


export struct GammaResult final
{
	std::map<double, double> vals;
	double gamma;
};
export GammaResult find_s(int l);

