/* Minimal entry point for the pinned Fraser DIMACS generator. */
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

#include "cnf_file_io.h"

int main(int argc, char **argv) {
    if (argc != 5) {
        return 2;
    }
    char *end;
    unsigned long order = strtoul(argv[4], &end, 10);
    if (end == argv[4] || *end || !order || order > UINT_MAX) {
        return 2;
    }
    FILE *graph_file = fopen(argv[1], "r");
    FILE *support_file = fopen(argv[2], "r");
    FILE *output = fopen(argv[3], "w");
    if (!graph_file || !support_file || !output) {
        return 3;
    }
    Graph *graph = readGraph(graph_file);
    Support *support = readSupport(support_file);
    if (!graph || !support) {
        return 4;
    }
    writeCNFForGraphSupportOrder(graph, support, (unsigned int)order, output);
    freeGraph(graph);
    freeSupport(support);
    if (fclose(output) || fclose(graph_file) || fclose(support_file)) {
        return 5;
    }
    /* Linux mm high-water mark excludes the Python parent's pre-exec RSS. */
    FILE *status = fopen("/proc/self/status", "r");
    if (!status) {
        return 6;
    }
    long peak;
    char line[256];
    while (fgets(line, sizeof line, status)) {
        if (sscanf(line, "VmHWM: %ld kB", &peak) == 1) {
            fclose(status);
            printf("%ld\n", peak);
            return 0;
        }
    }
    fclose(status);
    return 6;
}
