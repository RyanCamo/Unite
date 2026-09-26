rm calib*.log calib*.fits.gz

program=kcor.exe

echo ' Process calib files for JRK07 & CFA1,2 ... '
$program calib_Unite_CFA1.input         >& calib_Unite_CFA1.log &                     
$program calib_Unite_CFA2.input         >& calib_Unite_CFA2.log &  
$program calib_Unite_JRK07.input        >& calib_Unite_JRK07.log 

echo ' Process calib files for CNIa, SOUSA, LOSS1 & LOSS2 ... '
$program calib_Unite_CNIa.input         >& calib_Unite_CNIa.log & 
$program calib_Unite_SOUSA.input        >& calib_Unite_SOUSA.log & 
$program calib_Unite_LOSS1M.input       >& calib_Unite_LOSS1M.log & 
$program calib_Unite_LOSS2.input        >& calib_Unite_LOSS2.log 

echo ' Process calib files for CFA3,4 ... '
$program calib_Unite_CFA3K.input        >& calib_Unite_CFA3K.log &
$program calib_Unite_CFA3S.input        >& calib_Unite_CFA3S.log &
$program calib_Unite_CFA4P1N.input       >& calib_Unite_CFA4P1N.log &
$program calib_Unite_CFA4P2N.input       >& calib_Unite_CFA4P2N.log 

echo ' Process calib files for CSP & Foundation ... '
$program calib_Unite_CSPDR3.input       >& calib_Unite_CSPDR3.log &
$program calib_Unite_Foundation.input   >& calib_Unite_Foundation.log 

echo ' Process calib files for Combined Low-z ... '
$program calib_Unite_DES5YR_LOWZ.input  >& calib_Unite_DES5YR_LOWZ.log &        # Used for sims
$program calib_Unite_PP_LOWZ.input      >& calib_Unite_PP_LOWZ.log              # Used for sims

echo ' Process calib files for DES ... '
$program calib_Unite_DES-SN5YR.input    >& calib_Unite_DES-SN5YR.log           
$program calib_Unite_DES-SN3YR.input    >& calib_Unite_DES-SN3YR.log           # Used to re-do P+

echo ' Process calib files for PS1,SDSS,SNLS ... '
$program calib_Unite_PS1.input          >& calib_Unite_PS1.log &
$program calib_Unite_SDSS.input         >& calib_Unite_SDSS.log & 
$program calib_Unite_SNLS.input         >& calib_Unite_SNLS.log 

echo ' Process calib files for HST ... '
$program calib_Unite_HST.input          >& calib_Unite_HST.log &                # Used for sims
$program calib_Unite_HST_TREASURY.input >& calib_Unite_HST_TREASURY.log & 
$program calib_Unite_HST_SNAP.input     >& calib_Unite_HST_SNAP.log & 
$program calib_Unite_HST_CANDELS.input  >& calib_Unite_HST_CANDELS.log  


echo ' '
echo 'Wait few seconds and them gzip calib-fits files: '
sleep 4
gzip calib*.fits

echo ' '
echo ' Count fits files : '
ls -lt calib*.fits.gz 
ls calib*.fits.gz | wc