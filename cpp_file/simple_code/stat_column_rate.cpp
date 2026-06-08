#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_WORDS 1000

typedef struct {
    char *word;
    int count;
} WordCount;

int compare(const void *a, const void *b) {
    return ((WordCount*)b)->count - ((WordCount*)a)->count;
}

int main(int argc, char *argv[]) {
    char *filename = NULL;
    int column = 0;
    int top_count = 10; 
    char delim[10] = "\t";
    int i, found, total_count = 0;
    int all_flag = 0;
    double filter_threshold = 0.0; // 默认过滤阈值为万分之一

    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-c") == 0) {
            column = atoi(argv[++i]) - 1;
        } else if (strcmp(argv[i], "-d") == 0) {
            strncpy(delim, argv[++i], sizeof(delim) - 1);
            delim[sizeof(delim) - 1] = '\0';
        } else if (strcmp(argv[i], "-t") == 0) {
            if (strcmp(argv[i+1], "all") == 0) {
                all_flag = 1;
                i++;
            } else {
                top_count = atoi(argv[++i]);
            }
        } else if (strcmp(argv[i], "-f") == 0) {
            filter_threshold = atof(argv[++i]);
        } else {
            filename = argv[i];
        }
    }

    if (!filename || column < 0 || strlen(delim) == 0) {
        fprintf(stderr, "Usage: %s <filename> -c <column> -d <delimiter> [-t <top_count>|all] [-f <filter_threshold>]\n", argv[0]);
        return 1;
    }

    FILE *file = fopen(filename, "r");
    if (!file) {
        perror("Failed to open file");
        return 1;
    }

    char line[1024];
    WordCount *counts = (WordCount*)calloc(MAX_WORDS, sizeof(WordCount));
    int total_words = 0;

    while (fgets(line, sizeof(line), file)) {
        char *ptr = strtok(line, delim);
        int curr_col = 0;
        
        while (ptr != NULL && curr_col <= column) {
            if (curr_col == column) {
                found = 0;
                for (i = 0; i < total_words; i++) {
                    if (strcmp(counts[i].word, ptr) == 0) {
                        counts[i].count++;
                        found = 1;
                        break;
                    }
                }
                if (!found && total_words < MAX_WORDS) {
                    counts[total_words].word = strdup(ptr);
                    counts[total_words].count = 1;
                    total_words++;
                }
                total_count++;
                break;
            }
            ptr = strtok(NULL, delim);
            curr_col++;
        }
    }

    fclose(file);

    // 过滤低于阈值的单词
    WordCount *filtered_counts = (WordCount*)calloc(MAX_WORDS, sizeof(WordCount));
    int filtered_total_words = 0, filtered_total_count = 0;
    
    for (i = 0; i < total_words; i++) {
        double frequency = (double)counts[i].count / total_count;
        if (frequency >= filter_threshold) {
            filtered_counts[filtered_total_words] = counts[i];
            filtered_total_count += counts[i].count;
            filtered_total_words++;
        } else {
            free(counts[i].word); // 释放过滤掉的单词内存
        }
    }

    free(counts); // 释放原始计数数组

    qsort(filtered_counts, filtered_total_words, sizeof(WordCount), compare);

    top_count = (all_flag || filtered_total_words < top_count) ? filtered_total_words : top_count;
    printf("Top %d elements and their percentages:\n", top_count);
    for (i = 0; i < top_count; i++) {
        printf("%s: %.2f%%\n", filtered_counts[i].word, 100.0 * filtered_counts[i].count / filtered_total_count);
    }

    for (i = 0; i < filtered_total_words; i++) {
        free(filtered_counts[i].word);
    }
    free(filtered_counts);

    return 0;
}