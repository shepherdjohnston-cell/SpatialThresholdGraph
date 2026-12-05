#include "a4_api.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

struct KDTree{
    Point p;
    size_t index;
    size_t maxIndex;
    int axis;
    KDTree *lNode;
    KDTree *rNode;
};

static KDTree *kd_build_helper(const Point *points, size_t *scratchArray, int depth, size_t low, size_t high);
static coords(Point *p, int axis);
static void swap(size_t *a, size_t *b);
static size_t partition(const Point *points, size_t *scratchArray, size_t high, size_t low, size_t pivot, int axis);

KDTree *kd_build(const Point *points, size_t n){
    if (n == 0) return NULL;

    size_t *scratchArray = malloc(n * sizeof(*scratchArray));

    if (!scratchArray) return NULL;

    for (int i = 0; i < n; i++) scratchArray[i] = i;

    KDTree *root = kd_build_helper(points, scratchArray, 0, 0, n);

    free(scratchArray);
    return root;
    
}

static KDTree *kd_build_helper(const Point *points, size_t *scratchArray, int depth, size_t low, size_t high){
    if (low >= high) return NULL;
    int axis = depth % 3;

    srand(time(NULL));

    size_t medianI = scratchArrayQuickSelect(points, scratchArray, axis, low, high);

    KDTree *node = malloc(sizeof(KDTree));
    if (!node) return NULL;

    node->p = points[scratchArray[medianI]];
    node->index = scratchArray[medianI];
    node->axis = axis;
    node->lNode = kd_build_helper(points, scratchArray, depth + 1, low, medianI-1);
    node->rNode = kd_build_helper(points, scratchArray, depth + 1, medianI+1, high);
    return node; 
}

static size_t sractchArrayQuickSelect(Point *points, size_t *scratchArray, int axis, size_t low, size_t high){ 
    int length = high - low + 1;
    size_t k = high + floor((length - 1) / 2);

    size_t h = high;
    size_t l = low;

    while (low <= high){
        size_t pivot = (size_t)(rand() % length + low);

        size_t newP = partition(points, scratchArray, h, l, pivot, axis);
        
        if (newP == k) return newP;
        else if (k < newP) high = newP - 1;
        else low = newP + 1;
    }
}

static void swap(size_t *a, size_t *b){
    size_t temp = *a;
    *a = *b;
    *b = temp;
}

static size_t partition(const Points *points, size_t *scratchArray, size_t high, size_t low, size_t pivot, int axis){
    int pivot_val = coords(points+pivot, axis);

    swap(&scratchArray[pivot], &sratchArray[high]);
    int trav = low;

    for (int i = low; i < high; i++){
        if (coords(points+scratchArray[i], axis) < pivot_val) {
            swap(&scratchArray[trav], &scratchArray[i]);
            trav++;
        }
    }

    swap(&scratchArray[high], &scratchArray[trav]);
    return trav;

}

static coords(Point *p, int axis{
    switch (axis) {
        case 0: return p.x;
        case 1: return p.y;
        deafult: return p.z;
    }
}

size_t kd_cube_query(const KDTree *tree, Point center, double r,
                        size_t min_index, size_t *indices){


}

void kd_free(KDTree *tree){

}

GraphStats graph_stats(const Point *points, size_t n, double r){

}