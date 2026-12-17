#! /bin/sh

# Get the OOMPH-LIB root directory from a makefile
OOMPH_ROOT_DIR=$1

#Set the number of tests to be checked
NUM_TESTS=1

# Setup validation directory
#---------------------------
rm -rf Validation
mkdir Validation

#######################################################################

# Validation for isotropic growth of a traction-free unit cube
#-------------------------------------------------------------

cd Validation
mkdir RESLT

echo "Running isotropic growth validation "
../isotropic_growth >OUTPUT_isotropic_growth

echo "done"
echo " " >>validation.log
echo "Isotropic growth validation" >>validation.log
echo "---------------------------" >>validation.log
echo " " >>validation.log
echo "Validation directory: " >>validation.log
echo " " >>validation.log
echo "  " $(pwd) >>validation.log
echo " " >>validation.log
cat RESLT/trace.dat >res.dat

if test "$2" = "no_fpdiff"; then
    echo "dummy [OK] -- Can't run fpdiff.py because we don't have python or validata" >>validation.log
else
    $OOMPH_ROOT_DIR/scripts/fpdiff.py ../validata/res.dat.gz \
        res.dat 0.1 1.0e-10 >>validation.log
fi

# Append output to global validation log file
#--------------------------------------------
cat validation.log >>$OOMPH_ROOT_DIR/validation.log

cd ..

#######################################################################

#Check that we get the correct number of OKs
# validate_ok_count will exit with status
# 0 if all tests has passed.
# 1 if some tests failed.
# 2 if there are more 'OK' than expected.
. $OOMPH_ROOT_DIR/scripts/validate_ok_count

# Never get here
exit 10
