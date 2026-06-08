#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <cctype>

#define MAX_THREADS 48  // 最大线程数量设为48

struct thread_arg {
    char filename[256];
    char **queries;
    int num_queries;
};

void *thread_func(void *arg) {
    struct thread_arg *targ = (struct thread_arg *)arg;
    char command[1024];
    
    for (int i = 0; i < targ->num_queries; i++) {
        sprintf(command, "grep '%s' %s", targ->queries[i], targ->filename);
        system(command);
    }

    return NULL;
}

int main(int argc, char *argv[]) {
    pthread_t threads[MAX_THREADS];
    struct thread_arg args[MAX_THREADS] = {0};
    const char *basepath = "/share/backup01/database/blastdb/part_nr/accession2taxid_box/";

    if (argc < 2) {
        fprintf(stderr, "Usage: %s [query1] [query2] ...\n", argv[0]);
        return 1;
    }

    int current_thread = 0;

    for (int i = 1; i < argc && current_thread < MAX_THREADS; i++) {
        char letter = tolower(argv[i][0]);
        if (letter < 'a' || letter > 'z') continue;  // 跳过无效查询

        // 为每个查询创建一个线程
        int index = current_thread++;
        sprintf(args[index].filename, "%sfile_%c.txt", basepath, letter);
        args[index].queries = (char **)malloc(sizeof(char *));  // 显式类型转换
        args[index].queries[0] = argv[i];
        args[index].num_queries = 1;

        pthread_create(&threads[index], NULL, thread_func, &args[index]);
    }

    for (int i = 0; i < current_thread; i++) {
        pthread_join(threads[i], NULL);
        free(args[i].queries);
    }

    return 0;
}
