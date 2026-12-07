#include "a4_api.h"
#include <stdlib.h>
#include <math.h>

struct KDTree{
    Point p;
    size_t index;
    size_t maxIndex;
    int axis;
    KDTree *lNode;
    KDTree *rNode;
};


//Helper function declerations
static KDTree *kd_build_helper(const Point *points, size_t *scratchArray, int depth, size_t low, size_t high);
static double coords(const Point *p, int axis);
static void swap(size_t *a, size_t *b);
static size_t partition(const Point *points, size_t *scratchArray, size_t low, size_t high, size_t pivot, int axis);
static size_t query_helper(const KDTree *node, Point center, double r, size_t min_index, size_t *indices, size_t count);
static size_t uf_find(size_t *parent, size_t x);
static size_t scratchArrayQuickSelect(const Point *points, size_t *scratchArray, int axis, size_t low, size_t high);

//Main KD Tree build function
KDTree *kd_build(const Point *points, size_t n){
    //Parameter Checking
    if (n == 0) return NULL;

    //Index Array to be able to sort without changing orginal array
    size_t *scratchArray = malloc(n * sizeof(*scratchArray));
    if (!scratchArray) return NULL;

    //Adds unsorted 1-Size indices to array
    for (size_t i = 0; i < n; i++) scratchArray[i] = i;

    //Recursive Helper Function
    KDTree *root = kd_build_helper(points, scratchArray, 0, 0, n);

    free(scratchArray);
    return root;
}

size_t kd_cube_query(const KDTree *tree, Point center, double r,
                        size_t min_index, size_t *indices){
    return query_helper(tree, center, r, min_index, indices, 0);
}

void kd_free(KDTree *tree){
    if (!tree) return;

    kd_free(tree->lNode);
    kd_free(tree->rNode);
    free(tree);
}

GraphStats graph_stats(const Point *points, size_t n, double r) {
    GraphStats g = {0, 1};
    if (n <= 1) return g;

    KDTree *tree = kd_build(points, n);
    size_t *indices = malloc(n * sizeof *indices);
    size_t *parent = malloc(n * sizeof *parent);
    if (!tree || !indices || !parent) {
        kd_free(tree);
        free(indices);
        free(parent);
        g.connected = 0;
        return g;
    }

    for (size_t i = 0; i < n; i++) parent[i] = i;
    size_t components = n;

    for (size_t i = 0; i < n; i++) {
        size_t found = kd_cube_query(tree, points[i], r, i + 1, indices);
        for (size_t k = 0; k < found; k++) {
            size_t j = indices[k];
            double dx = points[j].x - points[i].x;
            double dy = points[j].y - points[i].y;
            double dz = points[j].z - points[i].z;
            if (dx * dx + dy * dy + dz * dz <= r * r) {
                g.edges++;
                size_t ri = uf_find(parent, i);
                size_t rj = uf_find(parent, j);
                if (ri != rj) {
                    parent[ri] = rj;
                    components--;
                }
            }
        }
    }

    g.connected = (components == 1);

    kd_free(tree);
    free(indices);
    free(parent);
    return g;
}

static KDTree *kd_build_helper(const Point *points, size_t *scratchArray, int depth, size_t low, size_t high){
    //End of array check to end recurssion
    if (low >= high) return NULL;

    //axis dimension depdonds on depth, to rotate between x,y,z
    int axis = depth % 3;

    //Sorts and selects scratch array to find median, returns the median index
    size_t medianI = scratchArrayQuickSelect(points, scratchArray, axis, low, high-1);

    //Create new node
    KDTree *node = malloc(sizeof(KDTree));
    if (!node) return NULL;

    //Inputting attributes of KDTree
    node->p = points[scratchArray[medianI]];
    node->index = scratchArray[medianI];
    node->axis = axis;
    node->lNode = kd_build_helper(points, scratchArray, depth + 1, low, medianI); //Recursively calls helper for anything left of median
    node->rNode = kd_build_helper(points, scratchArray, depth + 1, medianI+1, high);//Same for anything right of median
    
    node->maxIndex = node->index;
    if(node->lNode && node->lNode->maxIndex > node->maxIndex) node->maxIndex = node->lNode->maxIndex;
    if(node->rNode && node->rNode->maxIndex > node->maxIndex) node->maxIndex = node->rNode->maxIndex;
    
    return node; 
}

static size_t scratchArrayQuickSelect(const Point *points, size_t *scratchArray, int axis, size_t low, size_t high){ 

    //Calculates median index of the range
    size_t k = low + ((high - low) / 2);

    size_t h = high;
    size_t l = low;

    while (l <= h){

        //Finds random intial pivot point
        size_t pivot = (size_t)(l + rand() % (h-l+1));

        size_t newP = partition(points, scratchArray, l, h, pivot, axis);
        
        if (newP == k) return newP;
        else if (k < newP) h = newP - 1;
        else l = newP + 1;
    }
    return k;
}

static size_t partition(const Point *points, size_t *scratchArray, size_t low, size_t high, size_t pivot, int axis){

    //Original point's magnitude in this depth's axis
    double pivot_val = coords(points + scratchArray[pivot], axis);
    size_t pivot_idx = scratchArray[pivot];

    //Start with pivot at top every time
    swap(&scratchArray[pivot], &scratchArray[high]);
    size_t trav = low;

    //Quicksort 
    for (size_t i = low; i < high; i++){
        double c = coords(points+scratchArray[i], axis);
        if (c < pivot_val || (c == pivot_val && scratchArray[i] < pivot_idx)) {
            swap(&scratchArray[trav], &scratchArray[i]);
            trav++;
        }
    }

    swap(&scratchArray[high], &scratchArray[trav]);
    return trav; //median value index

}

//Quick two value swapping function
static void swap(size_t *a, size_t *b){
    size_t temp = *a;
    *a = *b;
    *b = temp;
}

//Returns point's magnitude in the given axis
static double coords(const Point *p, int axis){
    switch (axis) {
        case 0: return p->x;
        case 1: return p->y;
        default: return p->z;
    }
}

static size_t query_helper(const KDTree *node, Point center, double r, size_t min_index, size_t *indices, size_t count){
    if (node == NULL || node->maxIndex < min_index) return count;

    size_t newCount = count;
    if(node->index >= min_index && fabs(node->p.x - center.x) <= r 
                                && fabs(node->p.y - center.y) <= r 
                                && fabs(node->p.z - center.z) <= r){
        indices[newCount] = node->index;
        newCount++;
    }

    double s = coords(&node->p, node->axis);
    double c = coords(&center, node->axis);

    if (c-r <= s) newCount = query_helper(node->lNode, center, r, min_index, indices, newCount);
    if (c+r >= s) newCount = query_helper(node->rNode, center, r, min_index, indices, newCount);

    return newCount;
}

static size_t uf_find(size_t *parent, size_t x) {
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}