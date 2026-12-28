#include "list.h"

int main(int argc, char** argv) {
    if (argc != 8) {
        puts("closed_list mu x delta N q seconds file");
        return 1;
    }
    return build_list(argv, 1, nullptr);
}
