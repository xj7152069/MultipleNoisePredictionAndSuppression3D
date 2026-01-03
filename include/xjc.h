//Ԥ����
#ifndef XJC_H
#define XJC_H
#define ARMA_DONT_USE_WRAPPER
#define ARMA_DONT_USE_BLAS
#define ARMA_DONT_USE_OPENMP
#define ARMA_OPENMP_THREADS 1
/*@Xiang Jian, Used for Geophycise Research

*/
#include <iostream>
#include <stdio.h>
#include <cstring>
#include <string.h>
#include <fstream>
#include <iomanip>
#include <math.h>
#include <thread>
#include <future>
#include <time.h>
#include <algorithm>
#include <omp.h>
#include "./armadillo-9.800.2/include/armadillo"
//#include <armadillo>
using namespace arma;
using namespace std;

#include "./xjc.ray.h"

#include "./xj.include/mat.hpp"
#include "./xj.include/segyhead.hpp"
#include "./xj.include/readsegy.hpp"
#include "./xj.include/my_armadillo.hpp"
#include "./xj.include/function.hpp"

#include "./xj.include/CRMD3d.par.hpp"
#include "./xj.include/CRMD3d.matrixing.hpp"
#include "./xj.include/CRMD3d.fileIO.hpp"
#include "./xj.include/CRMD3d.predict.hpp"
#include "./xj.include/CRMD3d.match.hpp"

#endif






