#include "PACKAGES_CONFIG.h"
#include "CPP_OPTIONS.h"

CBOP
C     !ROUTINE: CPL_ISSM
C     !INTERFACE:
      SUBROUTINE CPL_ISSM( myTime, myIter, myThid )

C     !DESCRIPTION: \bv
C     *==================================================================
C     | SUBROUTINE cpl_issm
C     | o Couple MITgcm ocean model with ISSM ice sheet model
C     |
C     | Called every time step, before SHELFICE_THERMODYNAMICS.
C     | ISSM sends ice mass (kg/m^2) at the end of the coming coupling
C     | interval, computed without melt. MITgcm converts it to a mass
C     | tendency that SHELFICE_STEP_ICEMASS applies gradually, so ice
C     | mass never jumps. The tendency is relative to the current ocean
C     | ice mass, which also corrects any drift between the two models.
C     | MITgcm returns melt averaged over the coupling interval.
C     *==================================================================
C     \ev

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "SHELFICE_OPTIONS.h"
#include "SHELFICE.h"

C     !INPUT PARAMETERS:
      _RL     myTime
      INTEGER myIter, myThid
CEOP

#ifdef ALLOW_CPL_ISSM
#include "EESUPPORT.h"
      COMMON /CPL_MPI_ID/ mpiMyWid, toissmcomm
      INTEGER mpiMyWid, toissmcomm, mpiRC
      INTEGER mpistatus(MPI_STATUS_SIZE)
      COMMON /CPL_ISSM_TIME/ CouplingTime
      _R8 CouplingTime, IceModelTime, OceanModelTime
C     Melt accumulated since the last exchange, and number of steps
      COMMON /CPL_ISSM_MELT/ meltSum, nMelt
      _R8 meltSum(1:sNx,1:sNy,nSx,nSy)
      INTEGER nMelt
C     iceM0   :: ISSM ice mass at the start of the run
C     iceMass :: ISSM ice mass at the end of the coming interval
      _R8 iceM0  (1:sNx,1:sNy,nSx,nSy)
      _R8 iceMass(1:sNx,1:sNy,nSx,nSy)
      _R8 local  (1:sNx,1:sNy,nSx,nSy)
      _R8 xfer_array(Nx,Ny)
      INTEGER i, j, bi, bj, buffsize, nOne
      LOGICAL firstCall, exchangeNow, lastExchange

      buffsize  = Nx*Ny
      firstCall = myTime .EQ. startTime

      IF ( firstCall ) THEN
C--   Initialization: coupling interval, grid size, and coordinates
       IF ( myProcId .EQ. 0 ) THEN
        CALL MPI_RECV( CouplingTime, 1, MPI_DOUBLE_PRECISION, 0,
     &       10001000, toissmcomm, mpistatus, mpiRC )
       ENDIF
       CALL MPI_BCAST( CouplingTime, 1, MPI_DOUBLE_PRECISION, 0,
     &      MPI_COMM_MODEL, mpiRC )
       IF ( myProcId .EQ. 0 ) THEN
        nOne = Nx
        CALL MPI_SEND( nOne, 1, MPI_INTEGER, 0,
     &       10001003, toissmcomm, mpiRC )
        nOne = Ny
        CALL MPI_SEND( nOne, 1, MPI_INTEGER, 0,
     &       10001004, toissmcomm, mpiRC )
       ENDIF
       DO bj=1,nSy
        DO bi=1,nSx
         DO j=1,sNy
          DO i=1,sNx
           local(i,j,bi,bj)   = xC(i,j,bi,bj)
           meltSum(i,j,bi,bj) = 0.
          ENDDO
         ENDDO
        ENDDO
       ENDDO
       nMelt = 0
       CALL GATHER_2D_R8( xfer_array, local, Nx, Ny,
     &      .FALSE., .FALSE., myThid )
       IF ( myProcId .EQ. 0 ) CALL MPI_SEND( xfer_array, buffsize,
     &      MPI_DOUBLE_PRECISION, 0, 10001005, toissmcomm, mpiRC )
       DO bj=1,nSy
        DO bi=1,nSx
         DO j=1,sNy
          DO i=1,sNx
           local(i,j,bi,bj) = yC(i,j,bi,bj)
          ENDDO
         ENDDO
        ENDDO
       ENDDO
       CALL GATHER_2D_R8( xfer_array, local, Nx, Ny,
     &      .FALSE., .FALSE., myThid )
       IF ( myProcId .EQ. 0 ) CALL MPI_SEND( xfer_array, buffsize,
     &      MPI_DOUBLE_PRECISION, 0, 10001006, toissmcomm, mpiRC )
C      Initial ISSM ice mass
       CALL CPL_ISSM_RECV_MASS( iceM0, toissmcomm, myThid )
      ELSE
C--   Accumulate the melt that was applied during the last time step
       DO bj=1,nSy
        DO bi=1,nSx
         DO j=1,sNy
          DO i=1,sNx
           meltSum(i,j,bi,bj) = meltSum(i,j,bi,bj)
     &          + shelficeFreshWaterFlux(i,j,bi,bj)
          ENDDO
         ENDDO
        ENDDO
       ENDDO
       nMelt = nMelt + 1
      ENDIF

      exchangeNow  = .NOT.firstCall .AND.
     &     MOD( myTime-startTime+deltaT/2., CouplingTime ) .LT. deltaT
C     The last call is at endTime-deltaT. If the next exchange would come
C     later than that, ISSM is done and sends no more mass.
      lastExchange = myTime+CouplingTime .GT. endTime-deltaT/2.

      IF ( exchangeNow ) THEN
C--   Exchange times, then send time-mean melt to ISSM
       IF ( myProcId .EQ. 0 ) THEN
        CALL MPI_RECV( IceModelTime, 1, MPI_DOUBLE_PRECISION, 0,
     &       10001001, toissmcomm, mpistatus, mpiRC )
        OceanModelTime = myTime
        CALL MPI_SEND( OceanModelTime, 1, MPI_DOUBLE_PRECISION, 0,
     &       10001002, toissmcomm, mpiRC )
       ENDIF
       DO bj=1,nSy
        DO bi=1,nSx
         DO j=1,sNy
          DO i=1,sNx
           local(i,j,bi,bj)   = meltSum(i,j,bi,bj) / nMelt
           meltSum(i,j,bi,bj) = 0.
          ENDDO
         ENDDO
        ENDDO
       ENDDO
       nMelt = 0
       CALL GATHER_2D_R8( xfer_array, local, Nx, Ny,
     &      .FALSE., .FALSE., myThid )
       IF ( myProcId .EQ. 0 ) THEN
        CALL MPI_SEND( xfer_array, buffsize, MPI_DOUBLE_PRECISION, 0,
     &       10001007, toissmcomm, mpiRC )
        PRINT *, 'CPL_ISSM time ice, ocean, melt min, max: ',
     &       IceModelTime, OceanModelTime,
     &       MINVAL(xfer_array), MAXVAL(xfer_array)
       ENDIF
      ENDIF

      IF ( firstCall .OR. (exchangeNow .AND. .NOT.lastExchange) ) THEN
C--   Receive ice mass and convert it to a tendency
       CALL CPL_ISSM_RECV_MASS( iceMass, toissmcomm, myThid )
       DO bj=1,nSy
        DO bi=1,nSx
         DO j=1,sNy
          DO i=1,sNx
           shelfIceMassDynTendency(i,j,bi,bj) =
     &          ( iceMass(i,j,bi,bj) - shelficeMass(i,j,bi,bj) )
     &          / CouplingTime
           local(i,j,bi,bj) =
     &          iceMass(i,j,bi,bj) - shelficeMass(i,j,bi,bj)
          ENDDO
         ENDDO
        ENDDO
       ENDDO
       _EXCH_XY_RS( shelfIceMassDynTendency, myThid )
C      Report how far apart the two models' ice masses are
       CALL GATHER_2D_R8( xfer_array, local, Nx, Ny,
     &      .FALSE., .FALSE., myThid )
       IF ( myProcId .EQ. 0 ) PRINT *,
     &      'CPL_ISSM mass increment min, max, row of max |.|: ',
     &      MINVAL(xfer_array), MAXVAL(xfer_array),
     &      MAXLOC(ABS(xfer_array))
       IF ( firstCall ) THEN
        DO bj=1,nSy
         DO bi=1,nSx
          DO j=1,sNy
           DO i=1,sNx
            local(i,j,bi,bj) =
     &           iceM0(i,j,bi,bj) - shelficeMass(i,j,bi,bj)
           ENDDO
          ENDDO
         ENDDO
        ENDDO
        CALL GATHER_2D_R8( xfer_array, local, Nx, Ny,
     &       .FALSE., .FALSE., myThid )
        IF ( myProcId .EQ. 0 ) PRINT *,
     &       'CPL_ISSM initial ISSM-MITgcm mass min, max, row: ',
     &       MINVAL(xfer_array), MAXVAL(xfer_array),
     &       MAXLOC(ABS(xfer_array))
       ENDIF
      ENDIF
#endif /* ALLOW_CPL_ISSM */

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: CPL_ISSM_RECV_MASS
C     !INTERFACE:
      SUBROUTINE CPL_ISSM_RECV_MASS( mass, toissmcomm, myThid )
C     !DESCRIPTION:
C     Receive ISSM ice mass (kg/m^2). ISSM marks ice-free cells with
C     exactly 9999, which is also a possible mass (about 11 m of ice),
C     so only that exact value is treated as ice-free.

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "EESUPPORT.h"
      _R8 mass(1:sNx,1:sNy,nSx,nSy)
      INTEGER toissmcomm, myThid
CEOP
#ifdef ALLOW_CPL_ISSM
      INTEGER mpistatus(MPI_STATUS_SIZE), mpiRC
      INTEGER i, j, bi, bj
      _R8 xfer_array(Nx,Ny)

      IF ( myProcId .EQ. 0 ) CALL MPI_RECV( xfer_array, Nx*Ny,
     &     MPI_DOUBLE_PRECISION, 0, 10001008, toissmcomm,
     &     mpistatus, mpiRC )
      CALL SCATTER_2D_R8( xfer_array, mass, Nx, Ny,
     &     .FALSE., .FALSE., myThid )
      DO bj=1,nSy
       DO bi=1,nSx
        DO j=1,sNy
         DO i=1,sNx
          IF ( ABS(mass(i,j,bi,bj)-9999.D0) .LT. 1.D-6 )
     &         mass(i,j,bi,bj) = 0.
         ENDDO
        ENDDO
       ENDDO
      ENDDO
#endif /* ALLOW_CPL_ISSM */
      RETURN
      END
