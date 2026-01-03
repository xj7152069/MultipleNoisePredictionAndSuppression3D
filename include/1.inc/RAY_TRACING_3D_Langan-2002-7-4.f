*==========================================================*
*                 3D RAY TRACING FOR                       *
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
*  LINE_NUMBER: LINE NUMBER FOR TRAVELTIME CALCULATION
*  DLINE_INTERVAL: LINE INTERVAL FOR TRAVELTIME CALCULATION
*  NTP: TRAVLETIME CALCULATION POINT NUMBER
*  DS_X, DS_Y: TRAVLETIME CALCULATION POINT INTERVAL
*  SX_START, SY_START: THE FIRST TRAVLETIME CALCULATION POINT POSITION
*  SX_LEFT, SX_RIGHT: THE LEFT SIDE and RIGHT SIDE DISTANCE TO RAVLETIME CALCULATION POINT
*  SY_FRONT, SY_BACK: THE FRONT SIDE and BACK SIDE DISTANCE TO RAVLETIME CALCULATION POINT
*  VX_START, VY_START: THE START COORDINTATE OF THE VELOCITY FIELD 
*  NVX, NVY, NVZ: THE VELOCITY FIELD DIMENSION
*  DVX, DVY, DVZ: THE VELOCITY FIELD SAMPLE INTERVAL=THE TRAVELTIME CALCULATION STEP LENGTH
*  DEPTH: THE TRAVELTIME CALCULATION DEPTH
*  DZ: THE TRAVELTIME CALCULATION DEPTH STEP LENGTH 
*  Angle_START, Angle_INTERVAL, Angle_FINAL: THE START ANGLE, ANGLE INTERVAL and FINAL ANGLE 
*  Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL: THE START Azimutn, Azimuth Interval and Final Azimuth
*  KFLAG:  THE IDENTIFICATION OF THE INCIDENT POINT ON WHICH SIDE
*         =1, THE INNER POINT OF THE CELL
*         =2, THE POINT AT THE X-DIRECTIONAL SIDE 
*         =3, THE POINT AT THE Y-DIRECTIONAL SIDE
*         =4, THE POINT AT THE Z-DIRECTIONAL SIDE 
*
*  Lmax: THE TOTAL REQUIRED INNER MEMORY SPACE DIMENSION
*  BUFF: THE BUFFER FOR THE TOTAL WORKING SPACE
*==========================================================================================

      PROGRAM RAY_TRACING_with_Langan_3D   
      PARAMETER(Lmax=30000000)
      DIMENSION BUFF(Lmax)
  
      CHARACTER*256 Fn1, fn2, fn3

      WRITE(*,*) 'IF YOU INPUT THE OPERATING PARAMETERS FROM'
      WRITE(*,*) 'THE PARAMETER FILE , KEY IN ; 2'
      WRITE(*,*) 'ELSE, KEY IN ; 1'
      READ(*,*) IFLAG

      IF(IFLAG.EQ.1) THEN

        CALL KEYIN(FN1, FN2, FN3, LINE_NUMBER, DLINE_NUMBER, NTP,
     +   DS_X, DS_Y, SX_START, SY_START, SZ_START, KFLAG, SX_LEFT, 
     +   SX_RIGHT, SY_FRONT, SY_BACK, VX_START, VY_START,  
     +   NVX, NVY, NVZ, DVX, DVY, DVZ, DEPTH, DZ,
     +   Angle_START, Angle_INTERVAL, Angle_FINAL,
     +   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL)

      ELSE IF(IFLAG.EQ.2) THEN

        CALL READPAR(FN1, FN2, FN3, LINE_NUMBER, DLINE_NUMBER, NTP,
     +   DS_X, DS_Y, SX_START, SY_START, SZ_START, KFLAG, SX_LEFT, 
     +   SX_RIGHT, SY_FRONT, SY_BACK, VX_START, VY_START,  
     +   NVX, NVY, NVZ, DVX, DVY, DVZ, DEPTH, DZ,
     +   Angle_START, Angle_INTERVAL, Angle_FINAL,
     +   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL)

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
      NNY=(SY_FRONT+SY_BACK)/DVY+1

      L1=1
      L2=L1+NVX*NVY
      L3=L2+NNX*NNY*NZ
      
      CALL RAY_TRACING_3D(BUFF(L1), BUFF(L2), BUFF(L3), LINE_NUMBER, 
     +   DLINE_NUMBER, NTP, DS_X, DS_Y, SX_START, SY_START,
     +   SZ_START, KFLAG, SX_LEFT, SX_RIGHT, SY_FRONT, SY_BACK, 
     +   NNX, NNY, VX_START, VY_START, NVX, NVY, NVZ, 
     +   DVX, DVY, DVZ, NZ, DZ, 
     +   Angle_START, Angle_INTERVAL, Angle_FINAL,
     +   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
     +   FN1, Fn2, FN3)

      STOP
      END

*=========================================================================

      SUBROUTINE RAY_TRACING_3D(V_SLICE, VV, TIME, LINE_NUMBER,
     +   DLINE_NUMBER, NTP, DS_X, DS_Y, SX_START, SY_START, 
     +   SZ_START, KFLAG, SX_LEFT, SX_RIGHT, SY_FRONT, SY_BACK, 
     +   NNX, NNY, VX_START, VY_START, NVX, NVY, NVZ, 
     +   DVX, DVY, DVZ, NZ, DZ, 
     +   Angle_START, Angle_INTERVAL, Angle_FINAL,
     +   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
     +   FN1, Fn2, FN3)

*============================================================================
*     VARIABLE STATEMENTS:
*   SX_START, SY_START: THE FIRST TRAVLETIME CALCULATION POINT POSITION
*   SX_LEFT, SX_RIGHT: THE LEFT SIDE and RIGHT SIDE DISTANCE TO RAVLETIME CALCULATION POINT
*   SY_FRONT, SY_BACK: THE FRONT SIDE and BACK SIDE DISTANCE TO RAVLETIME CALCULATION POINT
*   VX_START, VY_START: THE START COORDINTATE OF THE VELOCITY FIELD 
*   NSX_LEFT_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   NSX_RIGHT_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   NSY_FRONT_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   NSY_BACK_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   NSZ_RELATIVE: THE RELATIVE GRID POINT NUMBER TO THE TRAVLETIME CALCULATION POINT
*   DSY_ABSOLUTE: THE ABSOLUTE COODINATE OF THE TRAVLETIME CALCULATION POINT TO THE VELOCITY FIELD
*   DSX_ABSOLUTE: THE ABSOLUTE COODINATE OF THE TRAVLETIME CALCULATION POINT TO THE VELOCITY FIELD
*   Angle_START, Angle_INTERVAL, Angle_FINAL: THE START ANGLE, ANGLE INTERVAL and FINAL ANGLE 
*   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL: THE START Azimutn, Azimuth Interval and Final Azimuth
*   KFLAG:  THE IDENTIFICATION OF THE INCIDENT POINT ON WHICH SIDE
*         =1, THE INNER POINT OF THE CELL
*         =2, THE POINT AT THE X-DIRECTIONAL SIDE 
*         =3, THE POINT AT THE Y-DIRECTIONAL SIDE
*         =4, THE POINT AT THE Z-DIRECTIONAL SIDE
*
*   TIME_TMP: THE TEMPORARY BUFFER FOR RESAMPLE THE DEPTH SAMPLE POINTS and FOR BYTES TRANSFORMATION
*   V_SLICE: THE BUFFER FOR THE CUT-SLICE OF THE VELOCITY FIELD
*   TIME: THE BUFFER FOR THE CALCULATED TRAVELTIME FIELD
*==================================================================================================

      INTEGER LINE_NUMBER, NTP, NVX, NVY, NVZ, NZ
      INTEGER NNX, NNY, KFLAG
      REAL    DLINE_NUMBER, DS_X, DS_Y, SX_START, SY_START, SZ_START
      REAL    SX_LEFT, SX_RIGHT, SY_FRONT, SY_BACK
      REAL    DVX, DVY, DVZ, DZ
      REAL    VX_START, VY_START
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      REAL    Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
		     
      DIMENSION V_SLICE(NVX, NVY)
      DIMENSION TIME(NNX, NNY, NZ), VV(NNX, NNY, NZ)

      CHARACTER*256 Fn1, Fn2, Fn3

      OPEN(12, FILE=FN1, ACCESS='DIRECT', RECL=4*NVX*NVY)

*===== open FN2, FN3 for recording the ray and traveltime file

      OPEN(25, FILE=FN2, status='unknown')
      OPEN(26, FILE=FN3, status='unknown')

*===== LOOP AROUND THE CROSS-LINE DIRECTION

      DO 6666 ILINE=1, LINE_NUMBER
       print*,'Number of line=', ILINE
       DSY_ABSOLUTE=SY_START+(ILINE-1)*DS_Y   
	 
*===== LOOP AROUND THE IN-LINE DIRECTION
   
       DO 8888 IPOINT=1, NTP
        print*,'Number of calculation point=', IPOINT
        DSX_ABSOLUTE=SX_START+(IPOINT-1)*DS_X
	         
        CALL ZERO_BUF(NNX, NNY, NZ, TIME, VV)

*===== READ THE CURRENT VELOCITY BLOCK INTO THE WORRKING BUFFER slowness
*===== FOR THE CURRENT POINT TRAVELTIME CALCULATION
        
        NSX_LEFT_RELATIVE=SX_LEFT/DVX
        NSX_RIGHT_RELATIVE=SX_RIGHT/DVX
      
        NSY_FRONT_RELATIVE=SY_FRONT/DVY
        NSY_BACK_RELATIVE=SY_BACK/DVY

        NSZ_RELATIVE=SZ_START/DZ
        IF(NSZ_RELATIVE.LT.1) NSZ_RELATIVE=1

        CALL READ_CURRENT_VELOCITY_BLOCK(V_SLICE, VV,
     +   NVX, NVY, VX_START, VY_START, NSX_LEFT_RELATIVE, 
     +   NSX_RIGHT_RELATIVE, NSY_FRONT_RELATIVE, 
     +   NSY_BACK_RELATIVE, DSX_ABSOLUTE, 
     +   DSY_ABSOLUTE, NNX, DVX, NNY,
     +   DVY, NZ, DZ)

       CALL RAYT_3D(VV, NNX, DX, NNY, DY, NZ, DZ, NSX_LEFT_RELATIVE, 
     +     NSY_FRONT_RELATIVE, NSZ_RELATIVE, Angle_START,  
     +     Angle_INTERVAL, Angle_FINAL, Azimuth_START, 
     +     Azimuth_INTERVAL, Azimuth_FINAL, KFLAG)
     
*===== WRITE THE CALCULATED TRAVELTIME OUTPUT THE DISK ACCORDING TO THE OUTPUT STEP LEGTH
*===== and 2-bytes FORMAT

c        CALL TRAVLETIME_INTERPOLATION_and_WRITE_DISK(TIME, NNX, DX, 
c     +      NNY, DY, NZ, DZ)

8888   CONTINUE

6666  CONTINUE

      CLOSE(12)
      CLOSE(25)
      CLOSE(26)

      RETURN
      END

*======================================================================

      SUBROUTINE ZERO_BUF(NX, NY, NZ, TIME, VV)

      INTEGER NX, NY, NZ
      DIMENSION TIME(NX, NY, NZ), VV(NX, NY, NZ)

      DO IX=1, NX
       DO IY=1, NY
        DO IZ=1, NZ
	   VV(IX, IY, IZ)=0.0
         TIME(IX, IY, IZ)=0.0
        END DO
       END DO
      END DO

      RETURN
      END

*==============================================================

      SUBROUTINE READ_CURRENT_VELOCITY_BLOCK(V_SLICE, VV,
     +   NVX, NVY, VX_START, VY_START, NSX_LEFT_RELATIVE, 
     +   NSX_RIGHT_RELATIVE, NSY_FRONT_RELATIVE, 
     +   NSY_BACK_RELATIVE, DSX_ABSOLUTE, 
     +   DSY_ABSOLUTE, NNX, DVX, NNY,
     +   DVY, NZ, DZ)

      INTEGER NSX_LEFT_RELATIVE, NSX_RIGHT_RELATIVE
      INTEGER NSY_FRONT_RELATIVE, NSY_BACK_RELATIVE
      INTEGER NVX, NVY, NNX, NNY, NZ
      REAL    DVX, DVY, DZ
      REAL    DSX_ABSOLUTE, DSY_ABSOLUTE
      REAL    VX_START, VY_START

      DIMENSION V_SLICE(NVX, NVY)
      DIMENSION VV(NNX, NNY, NZ)

      NSX_ABSOLUTE=(DSX_ABSOLUTE-VX_START)/DVX+1
      NSY_ABSOLUTE=(DSY_ABSOLUTE-VY_START)/DVY+1
      
      DO 8888 IZ=1, NZ

      READ(12, REC=IZ) ((V_SLICE(IVX, IVY), IVX=1, NVX), IVY=1, NVY)
	
      JVY=1
      DO IVY=NSY_ABSOLUTE-NSY_FRONT_RELATIVE, 
     +                    NSY_ABSOLUTE+NSY_BACK_RELATIVE
      
       IIVY=IVY
       IF(IIVY.LT.1) IIVY=1
       IF(IIVY.GT.NVY) IIVY=NVY

       JVX=1
        DO IVX=NSX_ABSOLUTE-NSX_LEFT_RELATIVE, 
     +                      NSX_ABSOLUTE+NSX_RIGHT_RELATIVE

        IIVX =IVX
        IF(IIVX.LT.1) IIVX=1
        IF(IIVX.GT.NVX) IIVX=NVX

        VV(JVX, JVY, IZ)=V_SLICE(IIVX, IIVY)

       JVX=JVX+1
       END DO
      JVY=JVY+1
      END DO
 
8888  CONTINUE
   
      RETURN
      END

*=============================================================================

      SUBROUTINE RAYT_3D(VV, NX, DX, NY, DY, NZ, DZ, 
     +   NSX_LEFT_RELATIVE, NSY_FRONT_RELATIVE, 
     +   NSZ_RELATIVE, Angle_START, Angle_INTERVAL, 
     +   Angle_FINAL, Azimuth_START, 
     +   Azimuth_INTERVAL, Azimuth_FINAL, KFLAG)
    
      INTEGER NX, NY, NZ, NSX_LEFT_RELATIVE, KFLAG
      INTEGER NSY_FRONT_RELATIVE, NSZ_RELATIVE
      REAL    DX, DY, DZ, X_S, Y_S, Z_S
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      REAL    Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
      DIMENSION VV(NX, NY, NZ)

*==============================================================

      X_s=NSX_LEFT_RELATIVE*DX
      Y_s=NSY_FRONT_RELATIVE*DY
      Z_s=NSZ_RELATIVE*DZ

      IR=1

      Azimuth=Azimuth_START
8888  CONTINUE
       Fai=Azimuth*PAI/180.0

       ANGLE=Angle_START

6666   CONTINUE

	 SITA=ANGLE*PAI/180.0
	 NSTART_F=1

	 CALL RAYT_3D1(IR, VV, X_s, Y_s, Z_s, FAI, SITA, NX, DX,
     +                   NY, DY, NZ, DZ, KFLAG, NSTART_F)

       ANGLE=ANGLE+Angle_INTERVAL
       IR=IR+1

       IF(ANGLE.LE.Angle_FINAL) GOTO 6666
      
	Azimuth=Azimuth+Azimuth_INTERVAL
      IF(Azimuth.LE.Azimuth_FINAL) GOTO 8888

*=============================================================
     
      RETURN
      END

*====================================================================
      
*=========================================================================

      SUBROUTINE RAYT_3D1(IR, VV, X_s, Y_s, Z_s, FAI, SITA, NX, DX, 
     +                    NY, DY, NZ, DZ, KFLAG, NSTART_F)

*========================================================================
*
*     VARIABLE DEMONSTRATION:
*
*     X_s    : X coordinate of the source point
*     Y_s    : Y coordinate of the source point
*     Z_s    : Z coordinate of the source point
*     N0_x   : X component of the directional vector at the source point
*     N0_y   : Y component of the directional vector at the source point
*     N0_z   : Z component of the directional vector at the source point
*     DX     : X directional interval
*     DY     : Y directional interval
*     DZ     : Z directional interval
*     NX     : X dimension of of the velocity field of the current shot
*     NY     : Y dimension of of the velocity field of the current shot
*     NZ     : Z dimension of of the velocity field of the current shot
*     NX_0   : X index at the source point
*     NY_0   : Y index at the source point
*     NZ_0   : Z index at the source point
*     V0     : the velocity at the source point
*     VV     : the velocity field 
*     LAMDA_x: the x_directional velocity gradient at the current point
*     LAMDA_y: the y_directional velocity gradient at the current point
*     LAMDA_z: the z_directional velocity gradient at the current point
*     KFLAG  : flag indendification : 
*              kflag=1, the inner point is in the cell 
*              kflag=2, the incident position is at a side of x axis 
*              kflag=3, the incident position is at a side of y axis 
*              kflag=4, the incident position is at a side of z axis
*========================================================================     
       
      REAL       R_X, R_Y, R_Z, R0_X, R0_Y, R0_Z      
      INTEGER    NX, NY, NZ, NSTART_F
      REAL       X_s, Y_s, Z_s, DX, DY, DZ
      REAL       RN0_x, RN0_y, RN0_z,  RN_x, RN_y, RN_z
      REAL       V0, SITA, Fai, S, TT
      REAL       RNX, RNY, RNZ
      REAL       PP, PP2, RLAMDA2
      REAL       RLAMDA_x, RLAMDA_y, RLAMDA_z
      DIMENSION  VV(NX, NY, NZ)
       
*====== BOUNDARY OF THE VELOCITY SPACE

      RNX=NX*DX
      RNY=NY*DY
      RNZ=NZ*DZ

*===== RAY DIRECTION AT SOURCE POINT 

      RN0_x=cos(SITA)*cos(Fai)
      RN0_y=cos(SITA)*sin(Fai)
      RN0_z=sin(SITA)

*===== COORDINATION OF SOURCE POINT 

      R0_X=X_S
      R0_Y=Y_S
      R0_Z=Z_S 
	       
      write(*,*) 'R0_X=', R0_X, 'R0_Y=', R0_Y, 'R0_Z=', R0_Z
      write(*,*) 'DX=', DX, 'DY=', DY, 'DZ=', DZ

*===== INITIAL VELOCITY

      NX_s=X_s/dx+1
      NY_s=Y_s/dy+1
      NZ_s=Z_s/dz+1

      V0=VV(NX_s, NY_s, NZ_s)

*===== WRITE OUT THE COORDINATE AND TRAVELTIME OF THE SOURCE POINT

      TT=0.0

      CALL WRITE_DISK(R0_X, R0_Y, R0_Z, TT, NSTART_F)

      KFLAG=2
      
      N_step=1     

8888  CONTINUE
       
      IX=R0_X/DX+1
      IY=R0_Y/DY+1
      IZ=R0_Z/DZ+1
	   
      CALL V_GRAD(RLAMDA_x, RLAMDA_y, RLAMDA_z, VV, DX, DY, DZ,
     +            IX, IY, IZ, NX, NY, NZ)

      CALL COMMON_VARIABLE(PP, PP2, RLAMDA2, RN0_X, RN0_Y, RN0_Z,
     +                     RLAMDA_X, RLAMDA_Y, RLAMDA_z)

      CALL ARC_LENGTH(S, R_X, R_Y, R_Z, R0_X, R0_Y, R0_Z, PP, PP2, 
     +       IX, IY, IZ, RLAMDA2, RLAMDA_X, RLAMDA_Y, RLAMDA_Z,
     +       RN0_X, RN0_Y, RN0_Z, V0, DX, DY, DZ, KFLAG) 
      
      CALL DIRECTION(RN_X, RN_Y, RN_Z, S, PP, PP2, RLAMDA2, 
     +               RLAMDA_X, RLAMDA_Y, RLAMDA_Z, RN0_x, 
     +               RN0_y, RN0_z, V0)
      
      CALL TRAVELTIME(TT, PP, PP2, RLAMDA2, S, V0)
      
      CALL WRITE_DISK(R_X, R_Y, R_Z, TT, NSTART_F)
     
      IF(((R_X.LT.1.0E-3).OR.(R_Y.LT.1.0E-3).OR.(R_Z.LT.1.0E-3)).OR.
     +   ((R_X.eq.RNX).OR.(R_Y.eq.RNY).OR.(R_Z.eq.RNZ)))   GOTO 6666

*===== The direction, coordinates and velocity is replaces by
*===== the new ones at the entry point

      V0=V0+(RLAMDA_x*(R_X-R0_X)+RLAMDA_y*(R_Y-R0_Y)
     +     +RLAMDA_z*(R_Z-R0_Z))

      R0_X=R_X
      R0_Y=R_Y
      R0_Z=R_Z
 
      RN0_X=RN_X
      RN0_Y=RN_Y
      RN0_Z=RN_Z
		     
      write(*,*) 'IR=', IR
      write(*,*) 'v0=', v0, 'R_X=', R_X, 'R_Y=', R_Y, 'R_Z=', R_Z
      write(*,*) 'RN_X=', RN_X, 'RN_Y=', RN_Y, 'RN_Z=', RN_Z
      write(*,*) 'S=', S, 'TT=', TT
      write(*,*) 'RLAMDA_X=', RLAMDA_X, 'RLAMDA_Y=', RLAMDA_Y
      write(*,*) 'RLAMDA_Z=', RLAMDA_Z
*============================================================

      N_step=N_step+1
      GOTO 8888

6666  CONTINUE
      
      RETURN
      END

*===== calculating the velocity gradient

       SUBROUTINE V_GRAD(RLAMDA_x, RLAMDA_y, RLAMDA_z, VV, DX, DY, DZ,
     +            IX, IY, IZ, NX, NY, NZ)

*===================================================================
*
*      VARIABLE DEMONSTRATION
*
*      IX   : the (X) index of the current cell
*      IY   : the (Y) index of the current cell
*      IZ   : the (Z) index of the current cell
*      NX   : X dimension of of the velocity field of the current shot
*      NY   : Y dimension of of the velocity field of the current shot
*      NZ   : Z dimension of of the velocity field of the current shot
*      VV   : the velocity field
*      DX   : X directional interval
*      DY   : Y directional interval
*      DZ   : Z directional interval
*      RLAMDA_x : the x component of the velocity vector
*                at the current cell
*      RLAMDA_y : the y component of the velocity vector
*                at the current cell
*      RLAMDA_z : the z component of the velocity vector
*                at the current cell
*====================================================================

	INTEGER IX, IY, IZ, NX, NY, NZ
	REAL    DX, DY, DZ
	REAL    RLAMDA_x, RLAMDA_y, RLAMDA_z
	REAL    VV(NX, NY, NZ)
	
*====== Case 1: left side area

	IF((IX.EQ.1).AND.(IY.GT.1.AND.IY.LT.NY)
     +          .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN
 
	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*====== Case 2: right side area

	ELSE IF((IX.EQ.NX).AND.(IY.GT.1.AND.IY.LT.NY)
     +                .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

	RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
        RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*===== Case 3: front side area

	ELSE IF((IY.EQ.1).AND.(IX.GT.1.AND.IX.LT.NX)
     +               .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*====== Case 4: bace side area 

	ELSE IF((IY.EQ.NY).AND.(IX.GT.1.AND.IX.LT.NX)
     +                .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*====== Case 5: upper side area

      ELSE IF((IZ.EQ.1).AND.(IX.GT.1.AND.IX.LT.NX)
     +               .AND.(IY.GT.1.AND.IY.LT.NY)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*====== Case 6: bottom side area 

	ELSE IF((IZ.EQ.NZ).AND.(IX.GT.1.AND.IX.LT.NX)
     +                .AND.(IY.GT.1.AND.IY.LT.NY)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*===== Case 7: Left and front upper corner

	ELSE IF((IX.EQ.1).AND.(IY.EQ.1).AND.(IZ.EQ.1)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*====== Case 8: right and front upper corner

	ELSE IF((IX.EQ.NX).AND.(IY.EQ.1).AND.(IZ.EQ.1)) THEN

	 RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*===== Case 9: right and back upper corner
 
	ELSE IF((IX.EQ.NX).AND.(IY.EQ.NY).AND.(IZ.EQ.1)) THEN

	 RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*====== Case 10: left and back upper corner

	ELSE IF((IX.EQ.1).AND.(IY.EQ.NY).AND.(IZ.EQ.1)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*===== Case 11: Left and front bottom corner

	ELSE IF((IX.EQ.1).AND.(IY.EQ.1).AND.(IZ.EQ.NZ)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
  	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*====== Case 12: right and front bottom corner

	ELSE IF((IX.EQ.NX).AND.(IY.EQ.1).AND.(IZ.EQ.NZ)) THEN

	 RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*===== Case 13: right and back bottom corner 

	ELSE IF((IX.EQ.NX).AND.(IY.EQ.NY).AND.(IZ.EQ.NZ)) THEN

	 RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*====== Case 14: left and back bottom corner

	ELSE IF((IX.EQ.1).AND.(IY.EQ.NY).AND.(IZ.EQ.NZ)) THEN

	 RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*====== Case 15: left and upper side line

      ELSE IF((IX.EQ.1).AND.(IY.GT.1.AND.IY.LT.NY)
     +                 .AND.(IZ.EQ.1)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*====== Case 16: right and upper side line

      ELSE IF((IX.EQ.NX).AND.(IY.GT.1.AND.IY.LT.NY)
     +                  .AND.(IZ.EQ.1)) THEN

         RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ 

*====== Case 17: front and upper side line

      ELSE IF((IX.GT.1.AND.IX.LT.NX).AND.(IY.EQ.1)
     +                              .AND.(IZ.EQ.1)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
 	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*====== Case 18: back and upper side line

      ELSE IF((IX.GT.1.AND.IX.LT.NX).AND.(IY.EQ.NY)
     +                              .AND.(IZ.EQ.1)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ))/DZ

*====== Case 19: left and bottom side line

      ELSE IF((IX.EQ.1).AND.(IY.GT.1.AND.IY.LT.NY)
     +                 .AND.(IZ.EQ.NZ)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*====== Case 20: right and bottom side line

      ELSE IF((IX.EQ.NX).AND.(IY.GT.1.AND.IY.LT.NY)
     +                  .AND.(IZ.EQ.NZ)) THEN

         RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ 

*====== Case 21: front and bottom side line

      ELSE IF((IX.GT.1.AND.IX.LT.NX).AND.(IY.EQ.1)
     +                              .AND.(IZ.EQ.NZ)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*====== Case 22: back and bottom side line

      ELSE IF((IX.GT.1.AND.IX.LT.NX).AND.(IY.EQ.NY)
     +                              .AND.(IZ.EQ.NZ)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
	 RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ)-VV(IX, IY, IZ-1))/DZ

*====== Case 23: left and front vertical side line

      ELSE IF((IX.EQ.1).AND.(IY.EQ.1)
     +                 .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*====== Case 24: right and front vertical side line

      ELSE IF((IX.EQ.NX).AND.(IY.EQ.1)
     +                 .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

         RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
	 RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY, IZ))/DY
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*====== Case 25: left and back vertical side line

      ELSE IF((IX.EQ.1).AND.(IY.EQ.NY)
     +                 .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

        RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX, IY, IZ))/DX
        RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
        RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*====== Case 26: right and back vertical side line

      ELSE IF((IX.EQ.NX).AND.(IY.EQ.NY)
     +                 .AND.(IZ.GT.1.AND.IZ.LT.NZ)) THEN

        RLAMDA_x=(VV(IX, IY, IZ)-VV(IX-1, IY, IZ))/DX
        RLAMDA_y=(VV(IX, IY, IZ)-VV(IX, IY-1, IZ))/DY
        RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

*======== Case 27: inner part 

      ELSE

         RLAMDA_x=(VV(IX+1, IY, IZ)-VV(IX-1, IY, IZ))/(2.0*DX)
         RLAMDA_y=(VV(IX, IY+1, IZ)-VV(IX, IY-1, IZ))/(2.0*DY)
         RLAMDA_z=(VV(IX, IY, IZ+1)-VV(IX, IY, IZ-1))/(2.0*DZ)

      END IF

      RETURN
      END

*======== Common Variable Calculation 

      SUBROUTINE COMMON_VARIABLE(PP, PP2, RLAMDA2, RN0_X, RN0_Y, 
     +       RN0_Z, RLAMDA_X, RLAMDA_Y, RLAMDA_z)
      
      REAL PP, PP2
      REAL RLAMDA_X, RLAMDA_Y, RLAMDA_z
      REAL RN0_X, RN0_Y, RN0_Z
      REAL RLAMDA2

      PP=RN0_X*RLAMDA_X+RN0_Y*RLAMDA_Y+RN0_Z*RLAMDA_Z
      PP2=PP*PP

      RLAMDA2=RLAMDA_X*RLAMDA_X+RLAMDA_Y*RLAMDA_Y+RLAMDA_Z*RLAMDA_Z

      RETURN
      END

*===== CALCULATING THE ARC LEBGTH

      SUBROUTINE ARC_LENGTH(S, R_X, R_Y, R_Z, R0_X, R0_Y, R0_Z, PP, PP2, 
     +       IX, IY, IZ, RLAMDA2, RLAMDA_X, RLAMDA_Y, RLAMDA_Z,
     +       RN0_X, RN0_Y, RN0_Z, V0, DX, DY, DZ, KFLAG) 

*=====================================================================
*
*       VARIABLE DEMONSTRATION
*
*        PP, PP2, RLAMDA2 : working variable
*        RLAMDA_x : the x component of the velocity vector
*                  at the current cell
*        RLAMDA_y : the y component of the velocity vector
*                  at the current cell
*        RLAMDA_z : the z component of the velocity vector
*                  at the current cell
*        S       : the arc length at the current cell
*        R_x     : the X coordinate of the emerging point 
*                  at the current cell
*        R_y     : the Y coordinate of the emerging point
*                  at the current cell 
*        R_z     : the Z coordinate of the emerging point
*                  at the current cell
*        RN0_x    : the X component of the directional vector 
*                  at the initial point
*        RN0_y    : the Y component of the directional vector 
*                  at the initial point
*        RN0_z    : the Z component of the directional vector 
*                  at the initial point
*        KFLAG  : flag indendification :
*              kflag=1, the inner point is in the cell
*              kflag=2, the incident position is at a side of x axis
*              kflag=3, the incident position is at a side of y axis
*              kflag=4, the incident position is at a side of z axis
*        V0      : The velocity at the initial point.
*        IX      : the index of the currect calculation point
*        IY      : the index of the current calculation point
*        IZ      : the index of the current calculation point
*=========================================================================
	 
      REAL DX, DY, DZ
      REAL PP, PP2, RN0_X, RN0_Y, RN0_Z
      REAL RLAMDA2, RLAMDA_X, RLAMDA_Y, RLAMDA_Z 
      REAL R_X, R_Y, R_Z, R0_x, R0_y, R0_z
      REAL S, V0
      INTEGER IX, IY, IZ, KFLAG

      S =0.0

*===== 8888

      IF(KFLAG.EQ.1) THEN

*======= Case 01:

	  IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	     
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN
	      
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2
	     
	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
	     
	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE
	   
	     S=S3
	   R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
        
	   END IF

*====== case 02:

	  ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.GE.0)) THEN

	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)
 
           R_Z=(IZ+1)*DZ
           CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
 
	   IF(S1.LT.AMIN1(S2, S3)) THEN
	     
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0,  RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  

	   END IF

*====== case 03:

	  ELSE IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.LT.0)) THEN
   
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
           CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)
	     	  
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
         
	   END IF

*===== case 04:

	  ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN
	    
	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4 
         
         END IF

*===== case 05:

       ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	     
	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN
	      
	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2
	     
	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
	     
	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE
	   
	   S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
        
	   END IF

*====== case 06:

	  ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.LE.0)) THEN

	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)
 
         R_Z=(IZ)*DZ
         CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
 
	   IF(S1.LT.AMIN1(S2, S3)) THEN
	     
	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0,  RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  

	   END IF

*===== case 07:

	  ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.GE.0)) THEN
   
	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
           CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)
	     	  
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
         
	   END IF

*====== case 08:

	  ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN
	    
	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4 

	   END IF

	 END IF

      ELSE IF(KFLAG.EQ.2) THEN

*======= Case 11:

	  IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	     
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN
	      
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2
	     
	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
	     
	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE
	   
	     S=S3
	   R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
        
	   END IF

*====== case 12:

	  ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.GE.0)) THEN

	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)
 
           R_Z=(IZ+1)*DZ
           CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
 
	   IF(S1.LT.AMIN1(S2, S3)) THEN
	     
	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0,  RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  

	   END IF

*====== case 13:

	  ELSE IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.LT.0)) THEN
   
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
           CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)
	     	  
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
         
	   END IF

*===== case 14:

	  ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN
	    
	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
		 R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4 
         
         END IF

*===== case 15:

       ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	     
	   R_X=(IX-1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN
	      
	     S=S1
	     R_X=(IX-1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2
	     
	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
	     
	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2,
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE
	   
	   S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
        
	   END IF

*====== case 16:

	  ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.LE.0)) THEN

	   R_X=(IX-1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)
 
         R_Z=(IZ)*DZ
         CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
 
	   IF(S1.LT.AMIN1(S2, S3)) THEN
	     
	     S=S1
	     R_X=(IX-1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0,  RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0,  RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  

	   END IF

*===== case 17:

	  ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.GE.0)) THEN
   
	   R_X=(IX-1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
           CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)
	     	  
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX-1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)

	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4     		  
         
	   END IF

*====== case 18:

	  ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN
	    
	   R_X=(IX-1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	 
	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX-1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
		 R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4 

	   END IF

	 END IF
	
      ELSE IF(KFLAG.EQ.3) THEN

*===== case 21
	   
	  IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	   
	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2
	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
		 R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4
           
	   END IF

*====== case 22:

       ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).OR.(RN0_Z.GE.0)) THEN

	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY-1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
      
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY-1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2,
     +                       RLAMDA_X, R0_X, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
		 R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*===== case 23:

	 ELSE IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.LE.0)) THEN
	     
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                        RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*====== case 24:

	 ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN

	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY-1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	    KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
  
	     S=S2
	     R_Y=(IY-1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X,  V0, RLAMDA2,
     +                       RLAMDA_Y, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

          S=S3
          R_Z=(IZ)*DZ
          CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
          CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
          KFLAG=4

	   END IF

*====== case 25:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	   
	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4
           
	   END IF

*====== case 26:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).OR.(RN0_Z.LE.0)) THEN

	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
      
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2,
     +                       RLAMDA_X, R0_X, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*===== case 27:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.GE.0)) THEN
	     
	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY-1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                        RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY-1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*====== case 28:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN

	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY-1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	    KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
  
	     S=S2
	     R_Y=(IY-1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X,  V0, RLAMDA2,
     +                       RLAMDA_Y, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

          S=S3
          R_Z=(IZ)*DZ
          CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
          CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
          KFLAG=4

        END IF

       END IF

      ELSE IF(KFLAG.EQ.4) THEN

*===== case 31:
	   
	 IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	   
	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4
           
	   END IF

*===== case 32:

	 ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).OR.(RN0_Z.GE.0)) THEN

	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
      
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
           CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2,
     +                       RLAMDA_X, R0_X, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
		 R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*===== case 33:

	 ELSE IF((RN0_X.GE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.LE.0)) THEN
	     
	   R_X=(IX+1)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ-1)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                        RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ-1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*===== case 34:

	 ELSE IF((RN0_X.GE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN

	   R_X=(IX+1)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ-1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX+1)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	    KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
  
	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X,  V0, RLAMDA2,
     +                       RLAMDA_Y, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

          S=S3
          R_Z=(IZ-1)*DZ
          CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
          CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
          KFLAG=4

	   END IF

*===== case 35:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).AND.(RN0_Z.GE.0)) THEN
	   
	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)
	   R_Y=(IY+1)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y, 
     +               RLAMDA2, RLAMDA_Y, V0)
           R_Z=(IZ+1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z, 
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4
           
	   END IF

*===== case 36:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.GE.0).OR.(RN0_Z.LE.0)) THEN

	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY+1)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ-1)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)
      
	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY+1)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2,
     +                       RLAMDA_X, R0_X, S)
	     CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ-1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*===== case 37:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.GE.0)) THEN
	     
	   R_X=(IX)*DX
	   CALL  CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY)*DY
	   CALL  CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ+1)*DZ
	   CALL  CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                        RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN

	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

           S=S3
           R_Z=(IZ+1)*DZ
           CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
           CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
           KFLAG=4

	   END IF

*===== case 38:

	 ELSE IF((RN0_X.LE.0).AND.(RN0_Y.LE.0).AND.(RN0_Z.LE.0)) THEN

	   R_X=(IX)*DX
	   CALL CALCUL_ARC_L(S1, R_X, R0_X, PP, PP2, RN0_X, 
     +               RLAMDA2, RLAMDA_X, V0)

	   R_Y=(IY)*DY
	   CALL CALCUL_ARC_L(S2, R_Y, R0_Y, PP, PP2, RN0_Y,
     +               RLAMDA2, RLAMDA_Y, V0)

           R_Z=(IZ-1)*DZ
	   CALL CALCUL_ARC_L(S3, R_Z, R0_Z, PP, PP2, RN0_Z,
     +               RLAMDA2, RLAMDA_Z, V0)

	   IF(S1.LT.AMIN1(S2, S3)) THEN

	     S=S1
	     R_X=(IX)*DX
	     CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2, 
     +                       RLAMDA_Y, R0_Y, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	    KFLAG=2

	   ELSE IF(S2.LT.AMIN1(S1, S3)) THEN
  
	     S=S2
	     R_Y=(IY)*DY
	     CALL COORDINATE(R_X, PP, PP2, RN0_X,  V0, RLAMDA2,
     +                       RLAMDA_Y, R0_X, S)
             CALL COORDINATE(R_Z, PP, PP2, RN0_Z, V0, RLAMDA2, 
     +                       RLAMDA_Z, R0_Z, S)
	     KFLAG=3

         ELSE 

          S=S3
          R_Z=(IZ-1)*DZ
          CALL COORDINATE(R_X, PP,  PP2, RN0_X, V0, RLAMDA2, 
     +                       RLAMDA_X, R0_X, S)
          CALL COORDINATE(R_Y, PP, PP2, RN0_Y, V0, RLAMDA2,
     +                       RLAMDA_Y, R0_Y, S)
          KFLAG=4

        END IF

       END IF

*===== 8888

      END IF  

      RETURN
      END
	 
*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
*     CALCULATING THE ARC LENGTH
*++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      SUBROUTINE CALCUL_ARC_L(S, R_xyz, R0_xyz, PP, PP2, RN0_xyz,
     +                        RLAMDA2, RLAMDA_xyz, V0)

*===============================================================
*
*      VARIABLE DEMONSTRATION:
*
*      PP, PP2, RLAMDA2 : working variable
*      R_XYZ      :  X or Y or Z coordinate at the current cell
*      R0_XYZ     :  X or Y or Z coordinate at the initial point
*      RN0_XYZ    :  the X (or Y or Z) component of the directional vector
*                    at the initial point
*      RLAMDA_xyz :  the X or Y or Z directional velocity gradient
*      R_xyz      :  X or Y or Z coordinate at the current cell
*      S          :  the arc length in the current cell
*
*===================================================================
      REAL    PP, PP2
      REAL    RN0_xyz, R_xyz, R0_xyz
      REAL    RLAMDA2, RLAMDA_xyz
      REAL    S, V0

      DOUBLE  PRECISION  X1, X2, X3, A, B, C, PRECISE
      DOUBLE  PRECISION  TMP1, TMP2

      TMP1 = RLAMDA2 - PP2
      TMP2 = RN0_xyz*PP-RLAMDA_xyz

      A = -3.0*V0*TMP2/(TMP1*RN0_xyz)
      B = -6.0*V0*V0/TMP1
      C = 6*V0*V0*(R_xyz-R0_xyz)/(TMP1*RN0_xyz)
	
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
     +    SQRT(R*R - Q*Q*Q))**(1.0/3)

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

      SUBROUTINE COORDINATE(R_XYZ, PP, PP2, RN0_XYZ, V0, RLAMDA2,
     +           RLAMDA_XYZ, R0_XYZ, S)

*===============================================================
*
*      VARIABLE DEMONSTRATION:
*
*      PP, PP2, RLAMDA2 : working variable
*      R_XYZ      :  X or Y or Z coordinate at the current cell
*      R0_XYZ     :  X or Y or Z coordinate at the initial point
*      RN0_XYZ    :  the X (or Y or Z) component of the directional vector
*                    at the initial point
*      RLAMDA_xyz :  the X or Y or Z directional velocity gradient
*      R_xyz      :  X or Y or Z coordinate at the current cell
*      S          :  the arc length in the current cell
*
*===================================================================

	REAL R_XYZ, R0_XYZ, RN0_XYZ
	REAL PP, PP2 
	REAL RLAMDA2, RLAMDA_XYZ
	REAL S, V0
	  
	R_XYZ=R0_XYZ+RN0_XYZ*S+(RN0_XYZ*PP-RLAMDA_XYZ)*S*S/(2.0*V0)
     +       -RN0_XYZ*(RLAMDA2-PP2)*S*S*S/(6.0*V0*V0)

	RETURN
	END

*===== calculating the emerging direction

      SUBROUTINE DIRECTION(RN_X, RN_Y, RN_Z, S, PP, PP2, RLAMDA2, 
     +               RLAMDA_X, RLAMDA_Y, RLAMDA_Z, RN0_x, 
     +               RN0_y, RN0_z, V0)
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
*      RLAMDA_z : the z component of the velocity vector
*                at the current cell
*      RN_x     : the x component of the directional vector
*                at the current emerging cell
*      RN_y     : the y component of the directional vector
*                at the current emerging cell
*      RN_z     : the z component of the directional vector
*                at the current emerging cell
*      RN0_X    : the x component of the directional vector
*                at the initial point
*      RN0_Y    :  the y component of the directional vector
*                at the initial point
*      RN0_Z    :  the z component of the directional vector
*                at the initial point
*      S       : the slowness of the current point
*      V0      : the velocity at the entrance point
*=================================================================

      REAL S
      REAL PP, PP2, RLAMDA2, V0
      REAL RLAMDA_x, RLAMDA_y, RLAMDA_z
      REAL RN0_x, RN0_y, RN0_z, RN_x, RN_y, RN_z

      RN_x=RN0_x+(RN0_x*PP-RLAMDA_x)*S/V0
     +     -RN0_x*(RLAMDA2-PP2)*S*S/(2.0*V0*V0)

      RN_y=RN0_y+(RN0_y*PP-RLAMDA_y)*S/V0
     +     -RN0_y*(RLAMDA2-PP2)*S*S/(2.0*V0*V0)

      RN_z=RN0_z+(RN0_z*PP-RLAMDA_z)*S/V0
     +     -RN0_z*(RLAMDA2-PP2)*S*S/(2.0*V0*V0)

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
      
	 SUBROUTINE WRITE_DISK(R_X, R_Y, R_Z, TT, NSTART_F)
	 REAL R_X, R_Y, R_Z, TT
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
	  WRITE(25,9999) R_X, R_Y, R_Z
	  NSTART_F=2
	ELSE 
	  WRITE(25,8888) R_X, R_Y, R_Z
	END IF

	 WRITE(26, *) R_X, R_Y, R_Z, TT

9999  FORMAT(1x,'MA',E14.5,E14.5)
8888  FORMAT(1x,'PA',E14.5,E14.5)

	RETURN
	END

*=================================================================
c        CALL TRAVLETIME_INTERPOLATION_and_WRITE_DISK(TIME, NNX, DX, 
c     +      NNY, DY, NZ, DZ)
*================================================================

      SUBROUTINE KEYIN(FN1, FN2, FN3, LINE_NUMBER, DLINE_NUMBER, NTP,
     +   DS_X, DS_Y, SX_START, SY_START, SZ_START, KFLAG, SX_LEFT,
     +   SX_RIGHT, SY_FRONT, SY_BACK, VX_START, VY_START, NVX,
     +   NVY, NVZ, DVX, DVY, DVZ, DEPTH, DZ,
     +   Angle_START, Angle_INTERVAL, Angle_FINAL,
     +   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL)

      INTEGER LINE_NUMBER, NTP, NVX, NVY, NVZ, KFLAG
      REAL    DLINE_NUMBER, DS_X, DS_Y
      REAL    SX_START, SY_START, SZ_START
      REAL    SX_LEFT, SX_RIGHT, SY_FRONT, SY_BACK
      REAL    DVX, DVY, DVZ, DEPTH, DZ
      REAL    VX_START, VY_START
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      REAL    Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
 
      CHARACTER*256 FN1, FN2, FN3

      OPEN(12, file='3D_RAY_TRACING.PAR')

       WRITE(*,*) 'input the velocity field filename'
       READ (*,'(a)') FN1
       WRITE(12, '(a)') FN1

       WRITE(*,*) 'input the ray filename'
       READ (*,'(a)') FN2
       WRITE(12, '(a)') FN2

       WRITE(*,*) 'input the travel time filename'
       READ (*,'(a)') FN3
       WRITE(12, '(a)') FN3
       
       WRITE(*,*) 'INPUT LINE NUMBER FOR TRAVELTIME CALCULATION'
       READ (*,*) LINE_NUMBER
       WRITE(12,*) LINE_NUMBER

       WRITE(*,*) 'INPUT LINE INTERVAL FOR TRAVELTIME CALCULATION'   
       READ (*,*) DLINE_INTERVAL
       WRITE(12,*) DLINE_INTERVAL

       WRITE(*,*) 'INPUT TRAVLETIME CALCULATION POINT NUMBER' 
       READ (*,*) NTP
       WRITE(12,*) NTP

       WRITE(*,*) 'INPUT TRAVLETIME CALCULATION POINT INTERVAL'
       WRITE(*,*) '(DS_X, DS_Y)'
       READ (*,*)  DS_X, DS_Y
       WRITE(12,*) DS_X, DS_Y

       WRITE(*,*) 'INPUT FIRST TRAVLETIME CALCULATION POINT POSITION'
       WRITE(*,*) '(SX_START, SY_START, SZ_START)'
       READ(*,*)   SX_START, SY_START, SZ_START
       WRITE(12,*) SX_START, SY_START, SZ_START

       WRITE(*,*) 'flag indendification of the ray incident point'
       WRITE(*,*) 'kflag=1, the inner point is in the cell'
       WRITE(*,*) 'kflag=2, the incident point is at a side of x axis'
       WRITE(*,*) 'kflag=3, the incident point is at a side of y axis'
       WRITE(*,*) 'kflag=4, the incident point is at a side of z axis'
       READ (*,*)  KFLAG
       WRITE(12,*) KFLAG

       WRITE(*,*) 'INPUT LEFT SIDE and RIGHT SIDE DISTANCE '
       WRITE(*,*) 'TO RAVLETIME CALCULATION POINT'
       WRITE(*,*) '(SX_LEFT, SX_RIGHT)'
       READ (*,*)  SX_LEFT, SX_RIGHT
       WRITE(12,*) SX_LEFT, SX_RIGHT

       WRITE(*,*) 'INPUT FRONT SIDE and BACK SIDE DISTANCE '
       WRITE(*,*) 'TO RAVLETIME CALCULATION POINT'
       WRITE(*,*) '(SY_FRONT, SY_BACK)'
       READ (*,*)  SY_FRONT, SY_BACK
       WRITE(12,*) SY_FRONT, SY_BACK       

       WRITE(*,*) 'INPUT THE START COORDINTATE OF THE VELOCITY FIELD'
       WRITE(*,*) '(VX_START, VY_START)(m)'
       READ (*,*) VX_START, VY_START
       WRITE(12,*) VX_START, VY_START

       WRITE(*,*) 'INPUT THE VELOCITY FIELD DIMENSION(NVX, NVY, NVZ)'
       READ (*,*)  NVX, NVY, NVZ
       WRITE(12,*) NVX, NVY, NVZ

       WRITE(*,*) 'INPUT THE VELOCITY FIELD SAMPLE INTERVAL'
       WRITE(*,*) '(DVX, DVY, DVZ)'
       READ (*,*)  DVX, DVY, DVZ
       WRITE(12,*) DVX, DVY, DVZ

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

       WRITE(*,*) 'input the start Azimuth, azimuth interval '
       WRITE(*,*) 'and final azimuth(0-360)'
       READ (*,*)  Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
       WRITE(12,*) Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL

       CLOSE(12)

      RETURN
      END

*=====================================================================

      SUBROUTINE READPAR(FN1, FN2, FN3, LINE_NUMBER, DLINE_NUMBER, 
     +   NTP, DS_X, DS_Y, SX_START, SY_START, SZ_START, KFLAG,
     +   SX_LEFT, SX_RIGHT, SY_FRONT, SY_BACK, VX_START, 
     +   VY_START, NVX, NVY, NVZ, DVX, DVY, DVZ, DEPTH, DZ,
     +   Angle_START, Angle_INTERVAL, Angle_FINAL,
     +   Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL)

      INTEGER LINE_NUMBER, NTP, NVX, NVY, NVZ, KFLAG
      REAL    DLINE_NUMBER, DS_X, DS_Y
      REAL    SX_START, SY_START, SZ_START
      REAL    SX_LEFT, SX_RIGHT, SY_FRONT, SY_BACK
      REAL    DVX, DVY, DVZ, DEPTH, DZ
      REAL    VX_START, VY_START
      REAL    Angle_START, Angle_INTERVAL, Angle_FINAL
      REAL    Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
      
      CHARACTER*256 FN1, FN2, FN3

      OPEN(12, file='3D_RAY_TRACING.PAR')

      WRITE(*,*) 'the velocity field filename'
      READ (12,'(a)') FN1
      WRITE(*, '(a)') FN1

      WRITE(*,*) 'the ray filename'
      READ (12,'(a)') FN2
      WRITE(*, '(a)') FN2

      WRITE(*,*) 'the travel time filename'
      READ (12,'(a)') FN3
      WRITE(*, '(a)') FN3
       
      WRITE(*,*) 'LINE NUMBER FOR TRAVELTIME CALCULATION'
      READ (12,*) LINE_NUMBER
      WRITE(*,*) LINE_NUMBER

      WRITE(*,*) 'LINE INTERVAL FOR TRAVELTIME CALCULATION'
      READ (12,*) DLINE_INTERVAL
      WRITE(*,*) DLINE_INTERVAL

      WRITE(*,*) 'TRAVLETIME CALCULATION POINT NUMBER'
      READ (12,*) NTP
      WRITE(*,*) NTP

      WRITE(*,*) 'TRAVLETIME CALCULATION POINT INTERVAL'
      WRITE(*,*) '(DS_X, DS_Y)'
      READ (12,*)  DS_X, DS_Y
      WRITE(*,*)   DS_X, DS_Y

      WRITE(*,*) 'THE FIRST TRAVLETIME CALCULATION POINT POSITION'
      READ (12,*) SX_START, SY_START, SZ_START
      WRITE(*,*)  SX_START, SY_START, SZ_START

      WRITE(*,*) 'flag indendification of the ray incident point'
      WRITE(*,*) 'kflag=1, the inner point is in the cell'
      WRITE(*,*) 'kflag=2, the incident point is at a side of x axis'
      WRITE(*,*) 'kflag=3, the incident point is at a side of y axis'
      WRITE(*,*) 'kflag=4, the incident point is at a side of z axis'
      READ (12,*) KFLAG
      WRITE(*,*)  KFLAG

      WRITE(*,*) 'THELEFT SIDE and RIGHT SIDE DISTANCE '
      WRITE(*,*) 'TO RAVLETIME CALCULATION POINT'
      READ (12,*) SX_LEFT, SX_RIGHT
      WRITE(*,*)  SX_LEFT, SX_RIGHT

      WRITE(*,*) 'THE FRONT SIDE and BACK SIDE DISTANCE '
      WRITE(*,*) 'TO RAVLETIME CALCULATION POINT'
      READ (12,*) SY_FRONT, SY_BACK
      WRITE(*,*)  SY_FRONT, SY_BACK

      WRITE(*,*) 'THE START COORDINTATE OF THE VELOCITY FIELD'
      WRITE(*,*) '(VX_START, VY_START)(m)'
      READ (12,*) VX_START, VY_START
      WRITE(*,*)  VX_START, VY_START

      WRITE(*,*) 'THE VELOCITY FIELD DIMENSION(NVX, NVY)'
      READ (12,*) NVX, NVY, NVZ
      WRITE(*,*)  NVX, NVY, NVZ

      WRITE(*,*) 'THE VELOCITY FIELD SAMPLE INTERVAL'
      WRITE(*,*) '(DVX, DVY, DVZ)'
      READ (12,*) DVX, DVY, DVZ
      WRITE(*,*)  DVX, DVY, DVZ

      WRITE(*,*) 'THE TRAVELTIME CALCULATION DEPTH'
      READ (12,*) DEPTH
      WRITE(*, *) DEPTH

      WRITE(*,*) 'THE TRAVELTIME CALCULATION DEPTH STEPLENGTH'
      READ (12,*) DZ
      WRITE(*,*)  DZ
       
      WRITE(*,*) 'the start angle, angle interval and final angle'
      READ (12,*) A_START, A_INTERVAL, A_FINAL
      WRITE(*,*) A_START, A_INTERVAL, A_FINAL

      WRITE(*,*) 'input the start Azimuth, azimuth interval '
      WRITE(*,*) 'and final azimuth(0-360)'
      READ (*,*)  Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL
      WRITE(12,*) Azimuth_START, Azimuth_INTERVAL, Azimuth_FINAL

      CLOSE(12)

      RETURN
      END

*================================================================
*
*          END  OF THE FILE
*
*================================================================
