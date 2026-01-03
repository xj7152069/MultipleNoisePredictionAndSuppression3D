#!/usr/bin/python3

import sys
import math
sys.path.append("./myModule")

import numpy as np
import matplotlib.pyplot as plt
from myModule import fileIO 
from myModule import matching 

nt=4096
ntrace=5760
nx=480
ny=12

fileOrig="./data/t3002.dat"

#shape=[nt,nx]
shape=[nt,ntrace]
origAll2d=fileIO.dataread2d(fileOrig,np.float32,shape)
#demAll2d=np.zeros([nt,nx],np.float32)

plt.rcParams['font.family'] = 'Times New Roman'
plt.figure(figsize=(10, 6), dpi=100)
plt.imshow(origAll2d, aspect='auto',cmap='gray',\
        interpolation='bicubic',vmin=-8, vmax=8)
plt.xlabel("Distance (m)", fontsize=15, fontweight='bold')
plt.ylabel("Depth (m)", fontsize=15, fontweight='bold')
plt.title('Sound', y=1.01, fontsize=15, fontweight='bold')
plt.xticks(np.arange(0, ntrace, ntrace/5), size=14, fontweight='bold')
plt.yticks(size=14, fontweight='bold')
cbar=plt.colorbar()
cbar.ax.tick_params(labelsize=14,)
plt.show()
#fileIO.datawrite2d("./data/dem.dat",demAll2d)




