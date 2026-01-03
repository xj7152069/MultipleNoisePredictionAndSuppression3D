*==========================================================*
*                 2D RAY TRACING FOR                       *
*        PRESTACK DEPTH MIGRATION , TOMOGRAPHY AND         *
*                 VELOCITY ANALYSIS                        *
*==========================================================*
*                                                          *
*                SHOOTING METHOD                           *
*                                                          *                
*==========================================================*
*                ALL RIGHTS RESERVED                       *
*==========================================================*
*                                                          *
*        DEPARTMENT OF GEOPHYSICS, School of Ocean and     *
*        Earth Science, TONGJI UNIVERSITY                  *
*                                                          *
*==========================================================*
*      DEMONSTRATION :                                     *
*                                                          *
*      AUTHOR     :   HERB.Wang                            *
*      DATE       :   2002.7                               *
*==========================================================*
*                                                          *
*     Reference :                                          *
*                                                          *
*     R.T. langan, I. Lerche, and R. T. Culter, Tracing    *
*     of rays through heterogenous media: An accurate and  *
*     efficient procedure.                                 *
*                                                         
*=======================================================================================
*     VARIABLE STATEMENTS:
*  FN1: THE VELOCITY FILENAME
*  FN2: THE TRAVEL TIME FILENAME
*  NTP: TRAVLETIME CALCULATION POINT NUMBER
*  DS_X: TRAVLETIME CALCULATION POINT INTERVAL
*  SX_START: THE FIRST TRAVLETIME CALCULATION POINT POSITION
*  SX_LEFT, SX_RIGHT: THE LEFT SIDE and RIGHT SIDE DISTANCE TO RAVLETIME CALCULATION POINT
*  VX_START: THE START COORDINTATE OF THE VELOCITY FIELD 
*  NVX, NVZ: THE VELOCITY FIELD DIMENSION
*  DVX, DVZ: THE VELOCITY FIELD SAMPLE INTERVAL=THE TRAVELTIME CALCULATION STEP LENGTH
*  DEPTH: THE TRAVELTIME CALCULATION DEPTH
*  DZ: THE TRAVELTIME CALCULATION DEPTH STEP LENGTH 
*  Angle_START, Angle_INTERVAL, Angle_FINAL: THE START ANGLE, ANGLE INTERVAL and FINAL ANGLE 
*  KFLAG:  THE IDENTIFICATION OF THE INCIDENT POINT ON WHICH SIDE
*         =1, THE INNER POINT OF THE CELL
*         =2, THE POINT AT THE HORIZONTAL SIDE OF THE CELL
*         =3, THE POINT AT THE VERTICAL SIDE OF THE CELL
*
*  Lmax: THE TOTAL REQUIRED INNER MEMORY SPACE DIMENSION
*  BUFF: THE BUFFER FOR THE TOTAL WORKING SPACE
*==========================================================================================

      PROGRAM RAY_TRACING_with_Langan_2D     
      PARAMETER(Lmax=30000000)
      DIMENSION BUFF(Lmax)
  
      CHARACTER*256 Fn1, fn2, fn3

      WRITE(*,*) 'IF YOU INPUT THE OPERATING PARAMETERS FROM'
      WRITE(*,*) 'THE PARAMETER FILE , KEY IN ; 2'
      WRITE(*,*) 'ELSE, KEY IN ; 1'
      READ(*,*) IFLAG

      IF(IFLAG.EQ.1) THEN

       CALL KEYIN(FN1, FN2, FN3, DS_X, SX_START, SZ_START, KFLAG, 
     +   SX_LEFT, SX_RIGHT, VX_START, NVX, NVZ, DVX, DVZ, DEPTH,  
     +   DZ, Angle_START, Angle_INTERVAL, Angle_FINAL)

      ELSE IF(IFLAG.EQ.2) THEN

       CALL READPAR(FN1, FN2, FN3, DS_X, SX_START, SZ_START, KFLAG, 
     +   SX_LEFT, SX_RIGHT, VX_START, NVX, NVZ, DVX, DVZ, DEPTH,    
     +   DZ, Angle_START, Angle_INTERVAL, Angle_FINAL)

      END IF

      NZ=DEPTH/DZ
      IF(NZ.GT.NVZ) THEN
       WRITE(*,*) 'THE DEFINED CALCULATION DEPTH IS TOO LARGE AND'
       WRITE(*,*) 'BEYOND THE DEPTH OF THE VELOCITY, PLEASE'
       WRITE(*,*) 'INPUT THE PARAMETER AGAIN'
       STOP
      END IF

      IF(DZ.NE.DVZ) THEN
       WRITE(*,*) 'THE CALCULATION GRID SPACE IN Z-DIRECTION '
       WRITE(*,*) 'IS NOT EQUAL TO THE GRID SPACE OF '
       WRITE(*,*) 'THE VELOCITY FIELD, PLEASE'
       WRITE(*,*) 'INPUT THE PARAMETER AGAIN'
       STOP
      END IF

      WRITE(*,*) 'YOU MUST RECORD YOUR DEFINED VELOCITY AS TO'
      WRITE(*,*) 'THE FOLLOWING REGULATION'
      WRITE(*,*) 'IN-LINE DIRECTION ---- INNER LOOP'
      WRITE(*,*) 'CROSS-LINE DIRECTION ---- OUTER LOOP'
      WRITE(*,*) 'IF YOU FOLLOW THE ABOVE REGULATION, KEYIN: 1'
      WRITE(*,*) 'ELSE, KEYIN: 2'
      READ (*,*) LFLAG

      IF(LFKAG.EQ.2) THEN
       WRITE(*,*) 'PLEASE REWRITE YOUR VELOCITY FIELD AGAIN '
       WRITE(*,*) 'AS TO THE CUT-SLICE'
       STOP
      END IF
	       
      NNX=(SX_LEFT+SX_RIGHT)/DVX+1
      
      L1=1
      L2=L1+NNX*NZ
      
      CALL RAY_TRACING_2D(BUFF(L1), BUFF(L2), DS_X, SX_START, 
     +   SZ_START, SX_LEFT, SX_RIGHT, VX_START, NNX, NVX,  
     +   DVX, DVZ, NZ, DZ, Angle_START, Angle_INTERVAL,
     +   Angle_FINAL, KFLAG, FN1, FN2, FN3)

      STOP
      END

*=========================================================================

      SUBROUTINE RAY_TRACING_2D(VV, TIME, DS_X, SX_START, 
     +   SZ_START, SX_LEFT, SX_RIGHT, VX_START, NNX, NVX,  
     +   DVX, DVZ, NZ, DZ, Angle_START, Angle_INTERVAL,
     +   Angle_FINAL, KFLAG, FN1, FN2, FN3)

*============================================================================
*     VARIABLE STATEMENTS:
*   SX_START: THE FIRST TRAVLETIME CALCULATION POINT POSITION
*   SX_LEFT, SX_RIGHT: THE LEFT SIDE and RIGHT SIDE DISTANCE TO RAVLETIME CALCULATION POINT
*   VX_START: THE START COORDINTATE OF THE VELOCITY FIELD 
*   NSX_LEFT_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   NSX_RIGHT_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   NSZ_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   DSX_ABSOLUTE: THE ABSOLUTE COODINATE OF THE TRAVLETIME CALCULATION POINT TO THE VELOCITY FIELD
*   Angle_START, Angle_INTERVAL, Angle_FINAL: THE START ANGLE, ANGLE INTERVAL and FINAL ANGLE 
*   KFLAG:  THE IDENTIFICATION OF THE INCIDENT POINT ON WHICH SIDE
*         =1, THE INNER POINT OF THE CELL
*         =2, THE POINT AT THE HORIZONTAL SIDE OF THE CELL
*         =3, THE POINT AT THE VERTICAL SIDE OF THE CELL 
*   TIME_TMP: THE TEMPORARY BUFFER FOR RESAMPLE THE DEPTH SAMPLE POINTS and FOR BYTES TRANSFORMATION
*   V_SLICE: THE BUFFER FOR THE CUT-SLICE OF THE VELOCITY FIELD
*   TIME: THE BUFFER FOR THE CALCULATED TRAVELTIME FIELD
*==================================================================================================

      INTEGER NNX, NVX, NZ, KFLAG
      REAL    DS_X, SX_START, SZ_START
      REAL    SX_LEFT, SX_RIGHT
      REAL    DVX, DVZ, DZ
      REAL    VX_START
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
		     
      DIMENSION TIME(NNX, NZ), VV(NNX, NZ)

      CHARACTER*256 Fn1, Fn2, Fn3

      OPEN(12, FILE=FN1, ACCESS='DIRECT', RECL=4*Nz)

*===== open FN2, FN3 for recording the ray and traveltime file

      OPEN(25, FILE=FN2, status='unknown')
      OPEN(26, FILE=FN3, status='unknown')

*===== LOOP AROUND THE IN-LINE DIRECTION
   
      DO 8888 IPOINT=1, NTP
        print*,'Number of calculation point=', IPOINT
        DSX_ABSOLUTE=SX_START+(IPOINT-1)*DS_X
	        
        CALL ZERO_BUF(NNX, NZ, TIME, VV)

*===== READ THE CURRENT VELOCITY BLOCK INTO THE WORRKING BUFFER slowness
*===== FOR THE CURRENT POINT TRAVELTIME CALCULATION
        
        NSX_LEFT_RELATIVE=SX_LEFT/DVX
        NSX_RIGHT_RELATIVE=SX_RIGHT/DVX
      
        NSZ_RELATIVE=SZ_START/DZ
        IF(NSZ_RELATIVE.LT.1) NSZ_RELATIVE=1

        CALL READ_CURRENT_VELOCITY_BLOCK(VV, NVX, VX_START,
     +    NSX_LEFT_RELATIVE, NSX_RIGHT_RELATIVE, DSX_ABSOLUTE, 
     +    NNX, DVX, NZ, DZ)

        CALL RAYT_2D(VV, NNX, DX, NZ, DZ, NSX_LEFT_RELATIVE, 
     +      NSZ_RELATIVE, Angle_START, Angle_INTERVAL, 
     +      Angle_FINAL, KFLAG)
     
*===== WRITE THE CALCULATED TRAVELTIME OUTPUT THE DISK ACCORDING TO THE OUTPUT STEP LEGTH
*===== and 2-bytes FORMAT

c      DO Iy=1, NNY, MY_STEP
c       DO Ix=1, NNX, MX_STEP
c        DO IZ=1, NZ
c         TIME_TMP(IZ)=TIME(IX, IY, IZ)
c        END DO
c        write(22,rec=Nrec) (TIME_TMP(jz), Jz=1, Nz, MZ_STEP)
c        NREC=NREC+1
c       ENDDO
c      ENDDO

6666   CONTINUE

8888  CONTINUE

      CLOSE(12)
      CLOSE(25)
      CLOSE(26)

      RETURN
      END

*===================================================================

      SUBROUTINE ZERO_BUF(NX, NZ, TIME, VV)

      INTEGER NX, NZ
      DIMENSION TIME(NX, NZ), VV(NX, NZ)

      DO IX=1, NX
       DO IZ=1, NZ
	    VV(IX, IZ)=0.0
          TIME(IX, IZ)=0.0
       END DO
      END DO
       RETURN
       END

*==============================================================

      SUBROUTINE READ_CURRENT_VELOCITY_BLOCK(VV, NVX, VX_START,
     +   NSX_LEFT_RELATIVE, NSX_RIGHT_RELATIVE, DSX_ABSOLUTE, 
     +   NNX, DVX, NZ, DZ)

      INTEGER NSX_LEFT_RELATIVE, NSX_RIGHT_RELATIVE
      INTEGER NVX, NNX, NZ
      REAL    DVX, DZ, DSX_ABSOLUTE, VX_START

      DIMENSION VV(NNX, NZ)

      NSX_ABSOLUTE=(DSX_ABSOLUTE-VX_START)/DVX+1
      
      JVX=1
      DO IVX=NSX_ABSOLUTE-NSX_LEFT_RELATIVE, 
     +                  NSX_ABSOLUTE+NSX_RIGHT_RELATIVE

        IIVX =IVX
        IF(IIVX.LT.1) IIVX=1
        IF(IIVX.GT.NVX) IIVX=NVX

        read(12, rec=IIVX) (VV(JVX, IZ), IZ=1, NZ)
     
       JVX=JVX+1
      END DO
   
      RETURN
      END

*==============================================================

      SUBROUTINE RAYT_2D(VV, NX, DX, NZ, DZ, NSX_LEFT_RELATIVE, 
     +      NSZ_RELATIVE, Angle_START, Angle_INTERVAL, 
     +      Angle_FINAL, KFLAG)
    
      INTEGER NX, NZ, NSX_LEFT_RELATIVE, NSZ_RELATIVE, KFLAG
      REAL    DX, DZ, X_S, Z_S
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      
      DIMENSION VV(NX, NZ)

*==============================================================

      X_s=NSX_LEFT_RELATIVE*DX
      Z_s=NSZ_RELATIVE*DZ

      IR=1

      ANGLE=Angle_START

6666   CONTINUE

	 SITA=ANGLE*PAI/180.0
	 NSTART_F=1

	 CALL RAYT_2D1(IR, VV, X_s, Z_s, SITA, NX, DX, NZ,
     +                 DZ, KFLAG, NSTART_F)

       ANGLE=ANGLE+Angle_INTERVAL
       IR=IR+1

      IF(ANGLE.LE.Angle_FINAL) GOTO 6666
      
*=============================================================
     
      RETURN
      END
    
*=========================================================================

      SUBROUTINE RAYT_2D1(IR, VV, X_s, Y_s, SITA, NX, DX, NY,
     +             DY, KFLAG, NSTART_F)

*========================================================================
*
*     VARIABLE DEMONSTRATION:
*
*     X_s    : X coordinate of the source point
*     Y_s    : Y coordinate of the source point
*     N0_x   : X component of the directional vector at the source point
*     N0_y   : Y component of the directional vector at the source point
*     DX     : X directional interval
*     DY     : Y directional interval
*     NX     : X dimension of the model
*     NY     : Y dimension of the model
*     NX_0   : X index at the source point
*     NY_0   : Y index at the source point
*     V0     : the velocity at the source point
*     VV     : the velocity field 
*     LAMDA_x: the x_directional velocity gradient at the current point
*     LAMDA_y: the y_directional velocity gradient at the current point
*     KFLAG  : flag indendification : 
*              Kflag=1, the incident position is in the inner part of the cell
*              kflag=2, the incident position is at a side of x axis 
*              kflag=3, the incident position is at a side of y axis 
*========================================================================     
       
       REAL       R_X, R_Y, R0_X, R0_Y      
       INTEGER    NX, NY, NSTART_F
       REAL       X_s, Y_s, DX, DY
       REAL       RN0_x, RN0_y, RN_x, RN_y
       REAL       V0, SITA, S, TT
       REAL       RNX, RNY
       REAL       PP, PP2, RLAMDA2
       REAL       RLAMDA_x, RLAMDA_y
       DIMENSION  VV(NX, NY)
       
*====== BOUNDARY OF THE VELOCITY SPACE

       RNX=NX*DX
       RNY=NY*DY

*===== SOURCE POINT DIRECTION
       RN0_x=cos(SITA)
       RN0_y=sin(SITA)

*===== COORDINATION OF SOURCE POINT 

       R0_X=X_S
       R0_Y=Y_S
       
       write(*,*) 'R0_X=', R0_X, 'R0_Y=', R0_Y
       write(*,*) 'DX=', DX, 'DY=', DY

*===== INITIAL VELOCITY

       NX_s=X_s/dx+1
       NY_s=Y_s/dy+1

       V0=VV(NX_s, NY_s)

*===== WRITE OUT THE COORDINATE AND TRAVELTIME OF THE SOURCE POINT

       TT=0.0

       CALL WRITE_DISK(R0_X, R0_Y, TT, NSTART_F)

      N_step=1     

1000  CONTINUE
       
      IX=R0_X/DX+1
      IY=R0_Y/DY+1
   
      CALL V_GRAD(RLAMDA_x, RLAMDA_y, VV, DX, DY,
     +            IX, IY, NX, NY)

      CALL COMMON_VARIABLE(PP, PP2, RLAMDA2, RN0_X, RN0_Y,
     +                     RLAMDA_X, RLAMDA_Y)

      CALL ARC_LENGTH (S, R_X, R_Y, R0_X, R0_Y, PP, PP2, IX, 
     +                 IY, RLAMDA2, RLAMDA_X, RLAMDA_Y,
     +                 RN0_X, RN0_Y, V0, 
     +                 DX, DY, KFLAG) 
      
      CALL DIRECTION(RN_X, RN_Y, S, PP, PP2, RLAMDA2, 
     +               RLAMDA_X, RLAMDA_Y, RN0_x, 
     +               RN0_y, V0)
      
      CALL TRAVELTIME(TT, PP, PP2, RLAMDA2, S, V0)
      
      CALL WRITE_DISK(R_X, R_Y, TT, NSTART_F)
     
      IF((R_X.LT.1.0E-3.OR.R_Y.LT.1.0E-3).OR.
     +    R_X.eq.RNX.OR.R_Y.eq.RNY)   GOTO 2222

*===== The direction, coordinates and velocity is replaces by
*===== the new ones at the entry point

      V0=V0+(RLAMDA_x*(R_X-R0_X)+RLAMDA_y*(R_Y-R0_Y))

      R0_X=R_X
      R0_Y=R_Y
 
      RN0_X=RN_X
      RN0_Y=RN_Y
	     
      write(*,*) 'IR=', IR
      write(*,*) 'v0=', v0, 'R_X=', R_X, 'R_Y=', R_Y
      write(*,*) 'RN_X=', RN_X, 'RN_Y=', RN_Y
      write(*,*) 'S=', S, 'TT=', TT
      write(*,*) 'RLAMDA_X=', RLAMDA_X, 'RLAMDA_Y=', RLAMDA_Y
*============================================================

      N_step=N_step+1
      GOTO 1000

2222  CONTINUE
      
      RETURN
      END

*===== calculating the velocity gradient

       SUBROUTINE V_GRAD(RLAMDA_x, RLAMDA_y, VV, DX, DY, 
     +                     IX, IY, NX, NY)

*===================================================================
*
*      VARIABLE DEMONSTRATION
*
*      IX   : the (X) index of the current cell
*      IY   : the (X) index of the current cell
*      NX   :  X dimension of the model
*      NY   :  Y dimension of the model
*      VV   : the velocity field
*      DX   : X directional interval
*      DY   : Y directional interval
*      RLAMDA_x : the x component of the velocity vector
*                at the current cell
*      RLAMDA_y : the y component of the velocity vector
*                at the current cell
*====================================================================

	INTEGER IX, IY, NX, NY
	REAL    DX, DY
	REAL    RLAMDA_x, RLAMDA_y
	REAL    VV(NX, NY)
	
	IF(IX.EQ.1.AND.(IY.GT.1.AND.IY.LT.NY)) THEN
 
	RLAMDA_x=(VV(IX+1, IY)-VV(IX, IY))/DX
	RLAMDA_y=(VV(IX, IY+1)-VV(IX, IY-1))/(2.0*DY)

	ELSE IF(IX.EQ.NX.AND.(IY.GT.1.AND.IY.LT.NY)) THEN

	RLAMDA_x=(VV(IX, IY)-VV(IX-1, IY))/DX
	RLAMDA_y=(VV(IX, IY+1)-VV(IX, IY-1))/(2.0*DY)

	ELSE IF(IY.EQ.1.AND.(IX.GT.1.AND.IX.LT.NX)) THEN

	 RLAMDA_x=(VV(IX+1, IY)-VV(IX-1, IY))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY+1)-VV(IX, IY))/DY

	ELSE IF(IY.EQ.NX.AND.(IX.GT.1.AND.IX.LT.NX)) THEN

	 RLAMDA_x=(VV(IX+1, IY)-VV(IX-1, IY))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY)-VV(IX, IY-1))/DY

	ELSE IF(IX.EQ.1.AND.IY.EQ.1) THEN

	 RLAMDA_x=(VV(IX+1, IY)-VV(IX, IY))/DX
	 RLAMDA_y=(VV(IX, IY+1)-VV(IX, IY))/DY

	ELSE IF(IX.EQ.1.AND.IY.EQ.NY) THEN

	 RLAMDA_x=(VV(IX+1, IY)-VV(IX, IY))/DX
	 RLAMDA_y=(VV(IX, IY)-VV(IX, IY-1))/DY

	ELSE IF(IX.EQ.NX.AND.IY.EQ.1) THEN

	 RLAMDA_x=(VV(IX, IY)-VV(IX-1, IY))/DX
	 RLAMDA_y=(VV(IX, IY+1)-VV(IX, IY))/DY

	ELSE IF(IX.EQ.NX.AND.IY.EQ.NY) THEN

	 RLAMDA_x=(VV(IX, IY)-VV(IX-1, IY))/DX
	 RLAMDA_y=(VV(IX, IY)-VV(IX, IY-1))/DY

	ELSE

	 RLAMDA_x=(VV(IX+1, IY)-VV(IX-1, IY))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY+1)-VV(IX, IY-1))/(2.0*DY)

	END IF

	 RETURN
	 END

*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      SUBROUTINE COMMON_VARIABLE(PP, PP2, RLAMDA2, RN0_X, RN0_Y,
     +                     RLAMDA_X, RLAMDA_Y)
      
      REAL PP, PP2
      REAL RLAMDA_X, RLAMDA_Y
      REAL RN0_X, RN0_Y
      REAL RLAMDA2

      PP=RN0_X*RLAMDA_X+RN0_Y*RLAMDA_Y
      PP2=PP*PP

      RLAMDA2=RLAMDA_X*RLAMDA_X+RLAMDA_Y*RLAMDA_Y

      RETURN
      END

*===== CALCULATING THE ARC LEBGTH

      SUBROUTINE ARC_LENGTH (S, R_X, R_Y, R0_x, R0_y, PP, PP2, IX, 
     +                       IY, RLAMDA2, RLAMDA_X, RLAMDA_Y,
     +                       RN0_X, RN0_Y, V0, 
     +                       DX, DY, KFLAG)

*=====================================================================
*
*       VARIABLE DEMONSTRATION
*
*        PP, PP2, RLAMDA2 : working variable
*        RLAMDA_x : the x component of the velocity vector
*                  at the current cell
*        RLAMDA_y : the y component of the velocity vector
*                  at the current cell
*        S       : the arc length at the current cell
*        R_x     : the X coordinate of the emerging point 
*                  at the current cell
*        R_y     : the Y coordinate of the emerging point
*                  at the current cell 
*        RN0_x    : the X component of the directional vector 
*                  at the initial point
*        RN0_y    : the Y component of the directional vector 
*                  at the initial point
*        KFLAG   : the flag identifing the incident position
*        V0      : The velocity at the initial point.
*        IX      : the index of the currect calculation point
*        IY      : the index of the current calculation point
*=========================================================================
	 
	 REAL DX, DY
	 REAL PP, PP2, RN0_X, RN0_Y
	 REAL RLAMDA2, RLAMDA_X, RLAMDA_Y 
	 REAL R_X, R_Y, R0_x, R0_y
	 REAL S, V0
	 INTEGER IX, IY, KFLAG

	 S =0.0

         
	 IF(KFLAG.EQ.1) THEN

*=====  Case 01:

	   IF(RN0_X.GE.0.AND.RN0_Y.GE.0) THEN
	     
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)
	  
	   IF(S1.LT.S2) THEN
	      
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	     

	   ELSE 
	     
	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*===== Case 02:

	   ELSE IF(RN0_X.GE.0.AND.RN0_Y.LE.0) THEN

	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN
	     
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0,  RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*====== Case 03:

	   ELSE IF(RN0_X.LE.0.AND.RN0_Y.GE.0) THEN
   
	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
	  
	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*===== Case 04:

	   ELSE IF(RN0_X.LE.0.AND.RN0_Y.LE.0) THEN
	    
	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

	 END IF

	 ELSE IF(KFLAG.EQ.2) THEN

*=====  Case 11:

	   IF(RN0_X.GE.0.AND.RN0_Y.GE.0) THEN
	     
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)
	  
	   IF(S1.LT.S2) THEN
	      
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	     

	   ELSE 
	     
	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*===== Case 12:

	   ELSE IF(RN0_X.GE.0.AND.RN0_Y.LE.0) THEN

	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN
	     
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0,  RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*====== Case 13:

	   ELSE IF(RN0_X.LE.0.AND.RN0_Y.GE.0) THEN
   
	   R_X=(IX-1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
	  
	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX-1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*===== Case 14:

	   ELSE IF(RN0_X.LE.0.AND.RN0_Y.LE.0) THEN
	    
	   R_X=(IX-1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX-1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

	 END IF
	
	 ELSE IF(KFLAG.EQ.3) THEN

*======	 Case 21:
   
	   IF(RN0_X.GE.0.AND.RN0_Y.GE.0) THEN
	   
	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*===== Case 22:

	   ELSE IF(RN0_X.GE.0.AND.RN0_Y.LE.0) THEN

	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY-1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY-1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2,
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*====== Case 23:

	   ELSE IF(RN0_X.LE.0.AND.RN0_Y.GE.0) THEN
	     
	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX)*DX
	      CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                        RLAMDA_Y, R0_Y, S)
	     KFLAG=2
	   ELSE

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
	     KFLAG=3
	   END IF

*====== Case 24:

	   ELSE IF(RN0_X.LE.0.AND.RN0_Y.LE.0) THEN

	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY-1)*DY
	   CALL   CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

	   IF(S1.LT.S2) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	    KFLAG=2
	   ELSE
  
	     S=S2
	     R_Y=(IY-1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X,  V0, RLAMDA2,
     +                       RLAMDA_Y, R0_X, S)
	     KFLAG=3
	   END IF

	  END IF

	 END IF  

	
	 RETURN
	 END

	 
*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*     CALCULATING THE ARC LENGTH
*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      SUBROUTINE CALCUL_ARC_L(S, R_xy, R0_xy, PP, PP2, RN0_xy, 
     +           RLAMDA2, RLAMDA_xy, V0)

*===============================================================
*
*      VARIABLE DEMONSTRATION:
*
*      PP, PP2, RLAMDA2 : working variable
*      R_XY  :  X or Y coordinate at the current cell
*      R0_XY :  X or Y coordinate at the initial point
*      RN0_XY :  the x (or y) component of the directional vector
*                at the initial point
*      RLAMDA_xy : the x or y directional velocity gradient
*      R_xy  :  x or y coordinate at the current cell
*      S     :  the arc length in the current cell
*
*===================================================================

      REAL    PP, PP2
      REAL    RN0_xy, R_xy, R0_xy
      REAL    RLAMDA2, RLAMDA_xy
      REAL    S, V0

      DOUBLE  PRECISION  X1, X2, X3, A, B, C, PRECISE
      DOUBLE  PRECISION  TMP1, TMP2

      TMP1 = RLAMDA2 - PP2
      TMP2 = RN0_xy*PP-RLAMDA_xy

      A = -3.0*V0*TMP2/(TMP1*RN0_xy)
      B = -6.0*V0*V0/TMP1
      C = 6*V0*V0*(R_xy-R0_xy)/(TMP1*RN0_xy)
	
      CALL CUBIC_ROOT_EQUATION(S, A, B, C, X1, X2, X3)

      RETURN
      END

*===============================================================
*    
*        Subroutine cubic_root_equation(a,b,c,x1,x2,x3)
*               
*        The equation:  x**3 + ax**2 + bx +c =0
*        The root:      x1, x2, x3
*
*        NOTE:   we only want the real roots    !!!
*        otherwise need modify the function  ???
*===============================================================

      SUBROUTINE CUBIC_ROOT_EQUATION(S, A, B, C, X1, X2, X3)

      REAL             S
      DOUBLE PRECISION A, B, C, X1, X2, X3
      DOUBLE PRECISION PI
      DOUBLE PRECISION Q, R, AA, BB, DLTA, SITA
      DOUBLE PRECISION RTMP

      PI = 3.141593
      Q =(A*A -3*B)/9.0
      R = (2*A*A*A - 9*A*B +27*C)/54
      DLTA = R*R - Q*Q*Q

      IF(DLTA.LT.0) THEN

       SITA = ACOS(R/SQRT(Q*Q*Q))
       X1 = -2.0*SQRT(Q)*COS(SITA/3.0) - A/3.0
       X2 = -2.0*SQRT(Q)*COS((SITA+2*PI)/3.0) - A/3.0
       X3 = -2.0*SQRT(Q)*COS((SITA-2*PI)/3.0) - A/3.0

       S_tmp=10000.0
       IF(X2.GT.0.AND.X3.GT.0) THEN
        IF(X2.LT.X3) THEN
         S_tmp = X2
        ELSE 
         S_tmp = X3
        END IF 
       ELSE IF(X2.GT.0.AND.X3.LT.0) THEN
        S_tmp = X2
       ELSE IF(X2.LT.0.AND.X3.GT.0) THEN
        S_tmp = X3
       END IF

       IF(X1.GT.0.AND.X1.LT.S_tmp) THEN
        S = X1
       ELSE IF(X1.LT.0) THEN
        S = S_tmp
       END IF               

      ELSE

       rtmp=1.0
       AA = -1.0*SIGN(rtmp, R)*(ABS(R) + 
     +       SQRT(R*R - Q*Q*Q))**(1.0/3)

       IF(AA.EQ.0) THEN
        BB = 0
       ELSE
        BB = Q/AA
       END IF

       X1 = AA+BB-A/3.0
 
       IF(X1.LT.0) THEN
        S=10000.0
       ELSE 
        S = X1
       END IF

      END IF

      RETURN
      END

*===== CALCULATING THE COORDINATES OF THE EMERGENCY POINT

      SUBROUTINE COORDINATE(R_XY, PP, PP2, RN0_XY, V0, RLAMDA2,  
     +                      RLAMDA_XY, R0_XY, S)

*===============================================================
*
*      VARIABLE DEMONSTRATION:
*
*      PP, PP2, RLAMDA2 : working variable
*      R_XY  :  X or Y coordinate at the current cell
*      R0_XY :  X or Y coordinate at the initial point
*      RN0_XY :  the x (or y) component of the directional vector
*                at the initial point
*      RLAMDA_xy : the x or y directional velocity gradient
*      R_xy  :  x or y coordinate at the current cell
*      S     :  the arc length in the current cell
*
*===================================================================

	REAL R_XY, R0_XY, RN0_XY
	REAL PP, PP2 
	REAL RLAMDA2, RLAMDA_XY
	REAL S, V0
	  
	R_XY=R0_XY+RN0_XY*S+(RN0_XY*PP-RLAMDA_XY)*S*S/(2.0*V0)
     +       -RN0_XY*(RLAMDA2-PP2)*S*S*S/(6.0*V0*V0)

	RETURN
	END

*===== calculating the emerging direction

      SUBROUTINE DIRECTION(RN_X, RN_Y, S, PP, PP2, 
     +                     RLAMDA2, RLAMDA_X, 
     +                     RLAMDA_Y, RN0_x,
     +                     RN0_y, V0)

*==============================================================
*
*      VARIABLE DEMONSTRATION
*
*      PP, PP2, RLAMDA2  : working variable
*      V0      : the velocity at the initial point
*      RLAMDA_x : the x component of the velocity vector
*                at the current cell
*      RLAMDA_y : the y component of the velocity vector
*                at the current cell
*      RN_x     : the x component of the directional vector
*                at the current emerging cell
*      RN_y     : the y component of the directional vector
*                at the current emerging cell
*      RN0_X    : the x component of the directional vector
*                at the initial point
*      RN0_Y    :  the y component of the directional vector
*                at the initial point
*      S       : the slowness of the current point
*      V0      : the velocity at the entrance point
*=================================================================

      REAL S
      REAL PP, PP2, RLAMDA2, V0
      REAL RLAMDA_x, RLAMDA_y
      REAL RN0_x, RN0_y, RN_x, RN_y

      RN_x=RN0_x+(RN0_x*PP-RLAMDA_x)*S/V0
     +     -RN0_x*(RLAMDA2-PP2)*S*S/(2.0*V0*V0)

      RN_y=RN0_y+(RN0_y*PP-RLAMDA_y)*S/V0
     +     -RN0_y*(RLAMDA2-PP2)*S*S/(2.0*V0*V0)

      RETURN
      END

*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*===== CALCULATING THE TRAVEL TIME  +++++++++++++++++++++++++++++++

       SUBROUTINE TRAVELTIME(TT, PP, PP2, RLAMDA2, S, V0)
	
*===============================================================
*
*      VARIABLE DEMONSTRATION:
*
*      TT  : the traveltime
*      PP  : working variable
*      PP2 : working variable
*      RLAMDA2 : working variable
*      S   : the arc length in the current cell
*      V0  : the velocity at the initial point
*
*==============================================================

	 REAL TT, PP, PP2, RLAMDA2
	 REAL S, V0

	 TT=TT+S/V0-PP*S*S/(2.0*V0*V0)
     +      +(RLAMDA2+PP2)*S*S*S/(6.0*V0*V0*V0)

	 RETURN
	 END

*================================================================
      
	 SUBROUTINE WRITE_DISK(R_X, R_Y, TT, NSTART_F)
	 REAL R_X, R_Y, TT
	 INTEGER NSTART_F

*================================================================
*
*     VARIABLE DEMONSTRATION:
*
*      R_X  : X COORDINATE OF THE CURRENT EMERGING POINT
*      R_Y  : Y COORDINATE OF THE CURRENT EMERGING POINT
*      TT   : TRAVEL TIME
*=================================================================
	  
	 IF(NSTART_F.EQ.1) THEN
	  WRITE(25,9999) R_X, R_Y
	  NSTART_F=2
	 ELSE 
	  WRITE(25,8888) R_X, R_Y
	 END IF

	 WRITE(26, *) R_X, R_Y, TT

9999     FORMAT(1x,'MA',E14.5,E14.5)
8888     FORMAT(1x,'PA',E14.5,E14.5)

	 RETURN
	 END

*================================================================

      SUBROUTINE KEYIN(FN1, FN2, FN3, DS_X, SX_START, SZ_START,
     +   KFLAG, SX_LEFT, SX_RIGHT, VX_START, NVX, NVZ, DVX, 
     +   DVZ, DEPTH, DZ, Angle_START, Angle_INTERVAL, 
     +   Angle_FINAL)

      INTEGER NVX, NVZ, Kflag
      REAL    DS_X, SX_START, SZ_START, SX_LEFT, SX_RIGHT
      REAL    DVX, DVZ, DEPTH, DZ, VX_START
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      
      CHARACTER*256 FN1, FN2, FN3

      OPEN(12, file='2D_RAY_TRACING.PAR')

       WRITE(*,*) 'input the velocity field filename'
       READ (*,'(a)') FN1
       WRITE(12, '(a)') FN1

       WRITE(*,*) 'input the ray filename'
       READ (*,'(a)') FN2
       WRITE(12, '(a)') FN2

       WRITE(*,*) 'input the travel time filename'
       READ (*,'(a)') FN3
       WRITE(12, '(a)') FN3

       WRITE(*,*) 'INPUT TRAVLETIME CALCULATION POINT NUMBER' 
       READ (*,*) NTP
       WRITE(12,*) NTP

       WRITE(*,*) 'INPUT TRAVLETIME CALCULATION POINT INTERVAL'
       WRITE(*,*) '(DS_X)'
       READ (*,*)  DS_X
       WRITE(12,*) DS_X

       WRITE(*,*) 'INPUT FIRST TRAVLETIME CALCULATION POINT POSITION'
       WRITE(*,*) '(SX_START, SZ_START)'
       READ(*,*)   SX_START, SZ_START
       WRITE(12,*) SX_START, SZ_START

       WRITE(*,*) 'THE IDENTIFICATION OF THE INCIDENT POINT'
       WRITE(*,*) 'ON WHICH SIDE'
       WRITE(*,*) 'Kflag=1, THE INNER POINT OF THE CELL'
       WRITE(*,*) 'Kflag=2, THE POINT AT THE HORIZONTAL SIDE'
       WRITE(*,*) 'Kflag=3, THE POINT AT THE VERTICAL SIDE'
       READ (*,*)  Kflag
       WRITE(12,*) Kflag

       WRITE(*,*) 'INPUT LEFT SIDE and RIGHT SIDE DISTANCE '
       WRITE(*,*) 'TO RAVLETIME CALCULATION POINT'
       WRITE(*,*) '(SX_LEFT, SX_RIGHT)'
       READ (*,*)  SX_LEFT, SX_RIGHT
       WRITE(12,*) SX_LEFT, SX_RIGHT

       WRITE(*,*) 'INPUT THE START COORDINTATE OF THE VELOCITY FIELD'
       WRITE(*,*) '(VX_START)(m)'
       READ (*,*)  VX_START
       WRITE(12,*) VX_START

       WRITE(*,*) 'INPUT THE VELOCITY FIELD DIMENSION(NVX, NVZ)'
       READ (*,*)  NVX, NVZ
       WRITE(12,*) NVX, NVZ

       WRITE(*,*) 'INPUT THE VELOCITY FIELD SAMPLE INTERVAL'
       WRITE(*,*) '(DVX, DVZ)'
       READ (*,*)  DVX, DVZ
       WRITE(12,*) DVX, DVZ

       WRITE(*,*) 'INPUT THE TRAVELTIME CALCULATION DEPTH'
       READ (*,*)   DEPTH
       WRITE(12, *) DEPTH

       WRITE(*,*) 'INPUT THE TRAVELTIME CALCULATION DEPTH STEPLENGTH'
       READ (*,*) DZ
       WRITE(12,*) DZ
       
       WRITE(*,*) 'input the start angle, angle interval '
       WRITE(*,*) 'and final angle(0-180)'
       READ (*,*)  Angle_START, Angle_INTERVAL, Angle_FINAL
       WRITE(12,*) Angle_START, Angle_INTERVAL, Angle_FINAL

       CLOSE(12)

      RETURN
      END

*=====================================================================

      SUBROUTINE READPAR(FN1, FN2, FN3, DS_X, SX_START, SZ_START, 
     +   KFLAG, SX_LEFT, SX_RIGHT, VX_START, NVX, NVZ, DVX, DVZ, 
     +   DEPTH, DZ, Angle_START, Angle_INTERVAL, Angle_FINAL)

      INTEGER NVX, NVZ, Kflag
      REAL    DS_X, SX_START, SZ_START, SX_LEFT, SX_RIGHT
      REAL    DVX, DVZ, DEPTH, DZ, VX_START
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      
      CHARACTER*256 FN1, FN2, FN3

      OPEN(12, file='2D_RAY_TRACING.PAR')

       WRITE(*,*) 'the velocity field filename'
       READ (12,'(a)') FN1
       WRITE(*, '(a)') FN1

       WRITE(*,*) 'the ray filename'
       READ (12,'(a)') FN2
       WRITE(*, '(a)') FN2

       WRITE(*,*) 'the travel time filename'
       READ (12,'(a)') FN3
       WRITE(*, '(a)') FN3
       
       WRITE(*,*) 'TRAVLETIME CALCULATION POINT NUMBER'
       READ (12,*) NTP
       WRITE(*,*) NTP

       WRITE(*,*) 'TRAVLETIME CALCULATION POINT INTERVAL'
       WRITE(*,*) '(DS_X)'
       READ (12,*)  DS_X
       WRITE(*,*)   DS_X

       WRITE(*,*) 'THE FIRST TRAVLETIME CALCULATION POINT POSITION'
       READ (12,*) SX_START, SZ_START
       WRITE(*,*)  SX_START, SZ_START

       WRITE(*,*) 'THE IDENTIFICATION OF THE INCIDENT POINT '
       WRITE(*,*) 'ON WHICH SIDE'
       WRITE(*,*) 'Kflag=1, THE INNER POINT OF THE CELL'
       WRITE(*,*) 'Kflag=2, THE POINT AT THE HORIZONTAL SIDE'
       WRITE(*,*) 'Kflag=3, THE POINT AT THE VERTICAL SIDE'
       READ (12,*) Kflag
       WRITE(*,*)  Kflag

       WRITE(*,*) 'THELEFT SIDE and RIGHT SIDE DISTANCE '
       WRITE(*,*) 'TO RAVLETIME CALCULATION POINT'
       READ (12,*) SX_LEFT, SX_RIGHT
       WRITE(*,*)  SX_LEFT, SX_RIGHT

       WRITE(*,*) 'THE START COORDINTATE OF THE VELOCITY FIELD'
       WRITE(*,*) '(VX_START)(m)'
       READ (12,*) VX_START
       WRITE(*,*)  VX_START

       WRITE(*,*) 'THE VELOCITY FIELD DIMENSION(NVX, NVY)'
       READ (12,*) NVX, NVZ
       WRITE(*,*)  NVX, NVZ

       WRITE(*,*) 'THE VELOCITY FIELD SAMPLE INTERVAL'
       WRITE(*,*) '(DVX, DVZ)'
       READ (12,*) DVX, DVZ
       WRITE(*,*)  DVX, DVZ

       WRITE(*,*) 'THE TRAVELTIME CALCULATION DEPTH'
       READ (12,*) DEPTH
       WRITE(*, *) DEPTH

       WRITE(*,*) 'THE TRAVELTIME CALCULATION DEPTH STEPLENGTH'
       READ (12,*) DZ
       WRITE(*,*)  DZ
       
       WRITE(*,*) 'the start angle, angle interval and final angle'
       READ (12,*) A_START, A_INTERVAL, A_FINAL
       WRITE(*,*) A_START, A_INTERVAL, A_FINAL

       CLOSE(12)

       RETURN
       END

*================================================================
*
*          END  OF THE FILE
*
*================================================================
