
mycomm="mpic++ -O3"
mycommFortran="mpif90 -O3"
#mycomm="c++ -O3"

mylib="-lgfortran -lpthread -fopenmp -std=c++11"
myin="./002.CRMD3d.Field.mpi.cpp"
myout="./CRMD3d.out"

rm -f ${myout}

#Run and input Par:
myrun="time mpirun -machinefile ./nodefile"
#myrun="time"
#filePar="./CRMD3d.df11.OBN.par"
filePar="./CRMD3d.T3002.par"

#生成fortranCode.o
${mycommFortran} -c ./include/1.inc/xj.ray.f90/caltime.sigle.f90 -o ./swap/caltime.sigle.o 

#生成main.o
${mycomm} -c $myin -o ./swap/main.o -fopenmp

#生成program test
${mycomm} -o $myout ./swap/*.o -lgfortran -lpthread -fopenmp

#运行程序
${myrun} ${myout} ${filePar}

rm -f *.mod


