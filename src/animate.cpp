import perc;

#include <print>
#include <cstdlib>
using namespace std;

#include <raylib.h>

static void usage()
{
	println("USAGE: animate <w> <h> <n> <p>");
	println("    <w>: window width");
	println("    <h>: window height");
	println("    <n>: number of grid points, i.e. enter n for an n x n grid");
	println("    <p>: probability (0.59275 is critical point)");
	exit(EXIT_FAILURE);
}

SimResult sim(int n, double p)
{
	SimResult res = simulate(n, p);
	if (res.found_cluster)
	{
		println("Found percolating cluster!");
	}
	return res;
}


int main(int argc, char *argv[])
{
	if (argc != 5)
		usage();
	
	const int win_w = stoi(argv[1]);
	const int win_h = stoi(argv[2]);
	const int n = stoi(argv[3]);
	const double p = stold(argv[4]);

	SimResult res = sim(n, p);
		
    SetTraceLogLevel(LOG_FATAL);
	InitWindow(win_w, win_h, "Percolation");
	SetTargetFPS(29);
	while (!WindowShouldClose()) {
        BeginDrawing();

		if (IsKeyPressed(KEY_Q))
			break;

		if (IsKeyPressed(KEY_R))
			res = sim(n, p);

        ClearBackground(BLACK);
        for (int i=1; i<n-1; ++i) {
            for (int j=1; j<n-1; ++j) {
                Color color = (res.sites[i][j] == OCCUPIED) ? WHITE : BLACK;
                DrawRectangle(j*(win_w/n), i*(win_h/n), (win_w/n), (win_h/n), color);
            }
        }

        EndDrawing();
    }
	CloseWindow();
}
