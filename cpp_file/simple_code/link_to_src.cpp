#include <iostream>
#include <unistd.h>
#include <libgen.h>
#include <limits.h>
#include <cstring>

int main(int argc, char *argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <file_name>" << std::endl;
        return 1;
    }

    const char *file_name = argv[1];
    char full_path[PATH_MAX];
    char link_path[PATH_MAX];
    const char *target_directory = "/share/work/wanghj/project_scr";

    // Gets the absolute path to the file
    if (realpath(file_name, full_path) == NULL) {
        perror("Error resolving full path of the file");
        return 1;
    }

    // Copy the file_name to pass to the basename, as the basename may modify the input
    char *modifiable_file_name = strdup(file_name);
    if (!modifiable_file_name) {
        perror("Failed to duplicate file_name");
        return 1;
    }

    // The full path to build a soft link
    snprintf(link_path, sizeof(link_path), "%s/%s", target_directory, basename(modifiable_file_name));

    // Create soft links
    if (symlink(full_path, link_path) == -1) {
        perror("Error creating symlink");
        free(modifiable_file_name);
        return 1;
    }

    free(modifiable_file_name);
    std::cout << "Symlink created: " << link_path << " -> " << full_path << std::endl;
    return 0;
}
