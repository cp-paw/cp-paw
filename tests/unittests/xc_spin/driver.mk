XC_FUNCTIONAL ?= SCAN
XC_MODEL ?=
XC_MODEL_PRECISION ?= published
XC_DEVICE ?= CPU

.PHONY: xc-spin-closed-test xc-spin-open-test xc-spin-device-test xc-spin-noncollinear-test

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

xc-spin-noncollinear-test: libpawfull.a
	mkdir -p unit-tests
	etc/f90pp $(CPPFLAGS) < $(BASEDIR)/tests/unittests/xc_spin/noncollinear.f90 > unit-tests/xc_noncollinear.f90
	$(LD) $(FCFLAGS) $(LDFLAGS) -I. -o unit-tests/xc_noncollinear.x unit-tests/xc_noncollinear.f90 libpawfull.a $(LIBS)
	./unit-tests/xc_noncollinear.x "$(XC_FUNCTIONAL)" "$(XC_MODEL)" "$(XC_MODEL_PRECISION)" "$(XC_DEVICE)"

.PHONY: scan-ibp-test
.PHONY: xc-spin-no-soc-guard-test
xc-spin-no-soc-guard-test: libpawfull.a
	mkdir -p unit-tests
	etc/f90pp $(CPPFLAGS) < $(BASEDIR)/tests/unittests/xc_spin/reject_spin_orbit.f90 > unit-tests/reject_spin_orbit.f90
	$(LD) $(FCFLAGS) $(LDFLAGS) -I. -o unit-tests/reject_spin_orbit.x unit-tests/reject_spin_orbit.f90 libpawfull.a $(LIBS)
	@rc=0; ./unit-tests/reject_spin_orbit.x "$(XC_FUNCTIONAL)" > unit-tests/reject_spin_orbit.log 2>&1 || rc=$$?; \
	  test "$$rc" -gt 0 && test "$$rc" -lt 128 && grep -Fq 'Multicollinear XC with spin-orbit coupling is not validated' unit-tests/reject_spin_orbit.log

scan-ibp-test: libpawfull.a
	mkdir -p unit-tests
	etc/f90pp $(CPPFLAGS) < $(BASEDIR)/tests/unittests/xc_spin/scan_ibp.f90 > unit-tests/scan_ibp.f90
	$(LD) $(FCFLAGS) $(LDFLAGS) -I. -o unit-tests/scan_ibp.x unit-tests/scan_ibp.f90 libpawfull.a $(LIBS)
	./unit-tests/scan_ibp.x
