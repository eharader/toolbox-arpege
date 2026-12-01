#!/bin/sh
#
# Helps to choose the parameters of an LAM grid
#
#
# output :
#   3 grid files : ${GEOM}_lonlat_C/${GEOM}_lonlat_CI/${GEOM}_lonlat_CIE
#
# Original : Michel Deque CNRM/GMGEC/EAC
#
# A.Alias oct 2015 - modifications to use on beaufix
# A.Alias jan 2021 - modifications to use on belenos
# A.Alias oct 2021 - modifications to use with arguments
#----------------------------------------------------
#
#
[ $# != 2 ] && {
echo " Usage : $0  domain_name name "
echo " domain_name : name of the domain"
echo " name : name of the configuration directory "
exit 1
}

CONFDIR=$2
[ ! -d $CONFDIR ] && {
echo " Directory $CONFDIR unknown "
exit 1
}

set -e
cd $CONFDIR
# 
# Domain Name
 GEOM=$1
# Grid size (CI+E) (see below acceptable values): 
 grep NLAT namel_e927.geoblocks | sed -e 's/,$//' >.aa
 grep NLON namel_e927.geoblocks | sed -e  's/,$//' >>.aa
# IZONE size
 grep NBZONL namel_c923.geoblocks| sed -e 's/,$//' |sed -e 's/NBZONL/IZONE/' >>.aa
# Grid size (CI) 
 grep NDLUXG namel_c923.geoblocks | sed -e  's/,$//' >>.aa
# Grid center
 grep ELAT0 namel_c923.geoblocks | sed -e  's/,$//' >>.aa
 grep ELON0 namel_c923.geoblocks | sed -e  's/,$//' >>.aa
# Grid resolution (km)
 grep EDELX namel_c923.geoblocks | sed -e  's/,$//' >>.aa
 grep EDELY namel_c923.geoblocks | sed -e  's/,$//' >>.aa
. ./.aa
/bin/rm .aa
 EDELX=`awk "BEGIN {aa=$EDELX/1000 ; print aa}"`
 EDELY=`awk "BEGIN {aa=$EDELY/1000 ; print aa}"`
 EZONE=`awk "BEGIN {aa=($NLON-$NDLUXG) ; print aa}"`
# Acceptable sizes
#  30  32  36  40  48  50  54  60  64  72  80  90  96
#  100  108  120  128  144  150  160  162  180  192  
#  200  216  240  250  256  270  288  
#  300  320  324  360  384
#  400  432  450  480
#  500
#
# Exemples:
# GEOM=EUC50 ;NLAT=128 ; NLON=128; ELAT0=50.4 ; ELON0=11.5; EDELX=50.  ; EDELY=50. 
# GEOM=EUC50 ;NLAT=144 ; NLON=144; ELAT0=48.5 ; ELON0=11.5; EDELX=50.  ; EDELY=50.
# GEOM=EUC12 ;NLAT=480 ; NLON=480; ELAT0=49.5 ; ELON0=10.5; EDELX=12.5 ; EDELY=12.5 # version retenue
# GEOM=EUC50 ;NLAT=144 ; NLON=144; ELAT0=49.5 ; ELON0=10.5; EDELX=50.  ; EDELY=50.   # version retenue
# GEOM=MAD150 ;NLAT=50 ; NLON=60; ELAT0=43. ; ELON0=15.; EDELX=150.  ; EDELY=150.   # version retenue
#
# Target directory that will be created if needed
 OUTPUT=$CONFDIR


TMP=$WORKDIR/tmp

echo " Tracé pour :

GEOM : $GEOM
NLAT : $NLAT
NLON : $NLON
ELAT0: $ELAT0
ELON0: $ELON0
EDELX/EDELY : $EDELX  $EDELY
OUTPUT  : $OUTPUT
"

#

[ ! -d $OUTPUT ] && mkdir $OUTPUT

[ ! -d $TMP ] && mkdir $TMP
cd $TMP

set +e
module purge >/dev/null 2>&1
set -e
module load intel >/dev/null 2>&1
module load netcdf_par/4.7.1_V2 >/dev/null 2>&1
module load gmt >/dev/null 2>&1
module load gdal >/dev/null 2>&1
module load zlib >/dev/null 2>&1

cat >S2.F <<EOF
      PROGRAM AFFTRI
C
      PARAMETER(NLON=$NLON,NLAT=$NLAT,N1=$IZONE,N2=$EZONE)
      DOUBLE PRECISION RR,AA,XLON0,XLAT0,COEF0,SINL0,CONV
      DOUBLE PRECISION COSL0
      DOUBLE PRECISION XX1,YY1
      DOUBLE PRECISION XX2,YY2
      DOUBLE PRECISION XXM,YYM
      DOUBLE PRECISION XXO,YYO
      DOUBLE PRECISION XLON(NLON,NLAT),XLAT(NLON,NLAT)
      DOUBLE PRECISION ELAT1,ELAT2,ELAT3,ELAT4
      DOUBLE PRECISION ELON1,ELON2,ELON3,ELON4
      DOUBLE PRECISION ELONM,ELATM
      DOUBLE PRECISION DX,DY,X11,Y11,XX,YY
C     POSITION DU CENTRE DE LA GRILLE
      ELAT0=$ELAT0
      ELON0=$ELON0
      PRINT *,'NDLON=',NLON,' NDGL=',NLAT
      PRINT *,'ELAT0=',ELAT0,' ELON0=',ELON0
      IF(ELAT0.EQ.0.) THEN ELAT0=0.01
      IF(ELAT0.LT.0.) THEN
        IHEM=-1
        ELAT0=-ELAT0
      ELSE
        IHEM=1
      ENDIF
C     RESOLUTION (KM)
      EDELX=$EDELX
      EDELY=$EDELY
C     TAILLE DU DOMAINE (C+I+E)
C     AUTRES PARAMETRES (A PRIORI LAISSER TELS QUELS)
      RA=6371.229
C
      DX=EDELX/RA
      DY=EDELY/RA
      XLON0=ELON0
      XLAT0=ELAT0
      ELONM=ELON0
      ELATM=ELAT0
      CONV=3.141592653589793/180.
      SINL0=SIN(CONV*XLAT0)
      ERPK=SINL0
      PRINT *,'ERPK=',ERPK
      COSL0=COS(CONV*XLAT0)
      COEF0=COSL0/SINL0*((1+SINL0)/COSL0)**SINL0
      CALL SPHTOPLA(CONV,SINL0,XLON0,XLAT0,COEF0,ELONM,ELATM,XXM,YYM)
      XXO=XXM-DX*(NLON-N2-1)/2.
      YYO=YYM-DY*(NLAT-N2-1)/2.
      IF(IHEM.EQ.-1)THEN
        YYO=YYO-N2*DY
      ENDIF
      DO JK=1,NLAT
      DO JI=1,NLON
        XX=XXO+(JI-1.)*DX
        YY=YYO+(JK-1.)*DY
        CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,
     S	XLON(JI,JK),XLAT(JI,JK),XX,YY)
      ENDDO
      ENDDO
      IF (IHEM.EQ.1) THEN
        DO JK=1,NLAT
        DO JI=1,NLON
          WRITE(1,'(2F10.4)')XLON(JI,JK),XLAT(JI,JK)
        ENDDO
        ENDDO
        DO JK=1,NLAT-N2
        DO JI=1,NLON-N2
          WRITE(2,'(2F10.4)')XLON(JI,JK),XLAT(JI,JK)
        ENDDO
        ENDDO
        DO JK=1+N1,NLAT-N1-N2
        DO JI=1+N1,NLON-N1-N2
          WRITE(3,'(2F10.4)')XLON(JI,JK),XLAT(JI,JK)
        ENDDO
        ENDDO
      ELSE
        DO JK=NLAT,1,-1
        DO JI=1,NLON
          WRITE(1,'(2F10.4)')XLON(JI,JK),-XLAT(JI,JK)
        ENDDO
        ENDDO
        DO JK=NLAT,N2+1,-1
        DO JI=1,NLON-N2
          WRITE(2,'(2F10.4)')XLON(JI,JK),-XLAT(JI,JK)
        ENDDO
        ENDDO
        DO JK=NLAT-N1,N1+N2+1,-1
        DO JI=1+N1,NLON-N1-N2
          WRITE(3,'(2F10.4)')XLON(JI,JK),-XLAT(JI,JK)
        ENDDO
        ENDDO
      ENDIF
      XX1=XXM-DX*(NLON-N1*2-N2-1.)/2.
      XX2=XXM+DX*(NLON-N1*2-N2-1.)/2.
      YY1=YYM-DY*(NLAT-N1*2-N2-1.)/2.
      YY2=YYM+DX*(NLAT-N1*2-N2-1.)/2.
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON1,ELAT1,XX1,YY1)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON2,ELAT2,XX2,YY1)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON3,ELAT3,XX1,YY2)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON4,ELAT4,XX2,YY2)
      PRINT *,' GRILLE C (SW SE NW NE) '
      IF (IHEM.EQ.1) THEN
        PRINT *, ELON1,ELAT1
        PRINT *, ELON2,ELAT2
        PRINT *, ELON3,ELAT3
        PRINT *, ELON4,ELAT4
      ELSE
        PRINT *, ELON3,-ELAT3
        PRINT *, ELON4,-ELAT4
        PRINT *, ELON1,-ELAT1
        PRINT *, ELON2,-ELAT2
      ENDIF
      XX1=XX1-DX*N1
      XX2=XX2+DX*N1
      YY1=YY1-DY*N1
      YY2=YY2+DY*N1
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON1,ELAT1,XX1,YY1)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON2,ELAT2,XX2,YY1)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON3,ELAT3,XX1,YY2)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON4,ELAT4,XX2,YY2)
      PRINT *,' GRILLE C+I (SW SE NW NE) '
      IF (IHEM.EQ.1) THEN
        PRINT *, ELON1,ELAT1
        PRINT *, ELON2,ELAT2
        PRINT *, ELON3,ELAT3
        PRINT *, ELON4,ELAT4
      ELSE
        PRINT *, ELON3,-ELAT3
        PRINT *, ELON4,-ELAT4
        PRINT *, ELON1,-ELAT1
        PRINT *, ELON2,-ELAT2
      ENDIF
      XX2=XX2+DX*N2
      YY2=YY2+DY*N2
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON1,ELAT1,XX1,YY1)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON2,ELAT2,XX2,YY1)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON3,ELAT3,XX1,YY2)
      CALL PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ELON4,ELAT4,XX2,YY2)
      PRINT *,' GRILLE C+I+E (SW SE NW NE) '
      IF (IHEM.EQ.1) THEN
        PRINT *, ELON1,ELAT1
        PRINT *, ELON2,ELAT2
        PRINT *, ELON3,ELAT3
        PRINT *, ELON4,ELAT4
      ELSE
        PRINT *, ELON3,-ELAT3
        PRINT *, ELON4,-ELAT4
        PRINT *, ELON1,-ELAT1
        PRINT *, ELON2,-ELAT2
      ENDIF
      STOP
      END
      SUBROUTINE SPHTOPLA(CONV,SINL0,XLON0,XLAT0,COEF0,ZLOR,ZLAR,XX,YY)
      DOUBLE PRECISION RR,AA,ZLOR,ZLAR,XLON0,XLAT0,COEF0,SINL0,CONV
      DOUBLE PRECISION XX,YY
      RR=COEF0*(COS(CONV*ZLAR)/(1+SIN(CONV*ZLAR)))**SINL0
      AA=CONV*(ZLOR-XLON0)*SINL0
      XX=RR*SIN(AA)
      YY=-RR*COS(AA)
      RETURN
      END
      SUBROUTINE PLATOSPH(CONV,SINL0,XLON0,XLAT0,COEF0,ZLOR,ZLAR,XX,YY)
      DOUBLE PRECISION RR,AA,ZLOR,ZLAR,XLON0,XLAT0,COEF0,SINL0,CONV
      DOUBLE PRECISION XX,YY
      RR=SQRT(XX**2+YY**2)
      AA=ATAN2(XX,-YY)
      ZLAR=90.-2.*ATAN((RR/COEF0)**(1./SINL0))/CONV
      ZLOR=XLON0+AA/(CONV*SINL0)
      RETURN
      END
EOF
gfortran -fconvert=big-endian S2.F
chmod +x a.out
./a.out
mv fort.1 $OUTPUT/${GEOM}_lonlat_CIE
mv fort.2 $OUTPUT/${GEOM}_lonlat_CI
mv fort.3 $OUTPUT/${GEOM}_lonlat_C
echo 
echo "  .............  fichiers   lonlat C/CI/CIE :  $OUTPUT/${GEOM}_lonlat_C $OUTPUT/${GEOM}_lonlat_CI $OUTPUT/${GEOM}_lonlat_CIE"
echo
echo " $0 : FINI ---"
echo
/bin/rm S2.F a.out 
