XC_FUNCTIONAL ?= SCAN
XC_MODEL ?=
XC_MODEL_PRECISION ?= published
XC_DEVICE ?= CPU

.PHONY: xc-spin-closed-test xc-spin-open-test xc-spin-device-test

unit-tests/xc_spin.x: libpawfull.a $(BASEDIR)/tests/unittests/xc_spin/collinear.f90
	mkdir -p unit-tests
	etc/f90pp $(CPPFLAGS) < $(BASEDIR)/tests/unittests/xc_spin/collinear.f90 > unit-tests/xc_spin.f90
	$(LD) $(FCFLAGS) $(LDFLAGS) -I. -o $@ unit-tests/xc_spin.f90 libpawfull.a $(LIBS)

xc-spin-closed-test: unit-tests/xc_spin.x
	./unit-tests/xc_spin.x "$(XC_FUNCTIONAL)" "$(XC_MODEL)" "$(XC_MODEL_PRECISION)" closed "$(XC_DEVICE)"

xc-spin-open-test: unit-tests/xc_spin.x
	./unit-tests/xc_spin.x "$(XC_FUNCTIONAL)" "$(XC_MODEL)" "$(XC_MODEL_PRECISION)" open "$(XC_DEVICE)"

xc-spin-device-test: unit-tests/xc_spin.x
	CPPAW_COLLINEAR_PROBE=./unit-tests/xc_spin.x python3 -m unittest discover \
	  -s "$(BASEDIR)/tests/unittests/xc_spin" -p test_collinear_device.py
