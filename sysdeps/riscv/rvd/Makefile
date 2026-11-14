ifeq ($(subdir),mathvec)

libmvec-sysdep_routines = \
	$(addprefix $(libmvec-vprefix)v_d_, $(libmvec-double-funcs)) \
	$(addsuffix _data, $(addprefix v_d_, $(libmvec-double-funcs-with-data))) \
	$(addprefix v_f_, $(libmvec-float-funcs)) \
	$(addsuffix _data, $(addprefix v_f_, $(libmvec-float-funcs-with-data))) \

libmvec-support-routines = \
  v_f_sleef_trig_data \

libmvec-sysdep_routines += $(libmvec-support-routines)

libmvec-source-original-routines = \
  v_f_acosf_original \
  v_f_acoshf_original \
  v_f_acospif_original \
  v_f_asinf_original \
  v_f_asinhf_original \
  v_f_asinpif_original \
  v_f_atanf_original \
  v_f_atanhf_original \
  v_f_atan2f_original \
  v_f_atanpif_original \
  v_f_atan2pif_original \
  v_d_exp2_original \
  v_f_exp2f_original \
  v_f_cbrtf_original \
  v_f_cosf_original \
  v_f_coshf_original \
  v_f_cospif_original \
  v_f_erfcf_original \
  v_f_erff_original \
  v_f_exp10f_original \
  v_f_expf_original \
  v_f_exp10m1f_original \
  v_f_log2f_original \
  v_f_log2p1f_original \
  v_f_exp2m1f_original \
  v_f_expm1f_original \
  v_f_fastcosf_original \
  v_f_fastpowf_original \
  v_f_fastsinf_original \
  v_d_hypot_original \
  v_f_hypotf_original \
  v_f_lgammaf_original \
  v_f_log10f_original \
  v_f_log10p1f_original \
  v_f_log1pf_original \
  v_f_sincosf_original \
  v_f_sincospif_original \
  v_f_sinf_original \
  v_f_sinhf_original \
  v_f_tanhf_original \
  v_f_sinpif_original \
  v_d_sqrt_original \
  v_f_sqrtf_original \
  v_f_tanf_original \
  v_f_tanpif_original \
  v_f_tgammaf_original

libmvec-sysdep_routines += $(libmvec-source-original-routines)
libmvec-routines += $(libmvec-sysdep_routines)

$(foreach f,$(libmvec-source-original-routines), \
  $(eval CFLAGS-$(f).c += -ffp-contract=off))

define riscv64-vector-cflags-template
CFLAGS-$(1).c += -march=rv64gcv -Wno-maybe-uninitialized -Wno-undef
endef

define riscv32-vector-cflags-template
CFLAGS-$(1).c += -march=rv32gcv -Wno-maybe-uninitialized -Wno-undef
endef

ifeq ($(config-machine),riscv64)
$(foreach f,$(libmvec-sysdep_routines), $(eval $(call riscv64-vector-cflags-template,$(f))))
endif

ifeq ($(config-machine),riscv32)
$(foreach f,$(libmvec-sysdep_routines), $(eval $(call riscv32-vector-cflags-template,$(f))))
endif

endif

ifeq ($(build-mathvec),yes)

bench-libmvec := $(bench-libmvec-double) $(bench-libmvec-float)

ifeq (${STATIC-BENCHTESTS},yes)
libmvec-benchtests = $(common-objpfx)mathvec/libmvec.a $(common-objpfx)math/libm.a
else
libmvec-benchtests = $(libmvec) $(libm)
endif

$(addprefix $(objpfx)bench-,$(bench-libmvec)): $(libmvec-benchtests)
$(foreach b,$(bench-libmvec),$(eval LDLIBS-bench-$(b) += $(libmvec)))

bench-libmvec-gen-deps = $(..)sysdeps/riscv/rvd/scripts/bench_libmvec_rvv.py \
		     $(..)sysdeps/riscv/rvd/v_math_variants.h \
		     $(..)sysdeps/riscv/rvd/Versions \
		     $(..)sysdeps/riscv/rvd/Makeconfig \
		     $(..)sysdeps/riscv/rvd/Makefile \
		     $(wildcard $(..)sysdeps/riscv/rvd/v_*_original.c) \
		     $(wildcard $(..)benchtests/libmvec/*-inputs) \
		     $(wildcard $(..)benchtests/*-inputs)

bench-libmvec-deps = $(bench-libmvec-gen-deps) \
		     $(..)benchtests/bench-libmvec-skeleton.c \
		     $(..)sysdeps/riscv/rvd/bench-libmvec-arch.h \
		     bench-timing.h Makefile

# Keep generated sources so a second build can check their dependencies
# instead of recreating an implicit-rule intermediate on every invocation.
.SECONDARY: $(addprefix $(objpfx)bench-,$(addsuffix .c,$(bench-libmvec)))

$(objpfx)bench-float-%.c: $(bench-libmvec-deps)
	$(PYTHON) $(..)sysdeps/riscv/rvd/scripts/bench_libmvec_rvv.py $(basename $(@F)) > $@-tmp
	mv -f $@-tmp $@

$(objpfx)bench-double-%.c: $(bench-libmvec-deps)
	$(PYTHON) $(..)sysdeps/riscv/rvd/scripts/bench_libmvec_rvv.py $(basename $(@F)) > $@-tmp
	mv -f $@-tmp $@

define riscv64-bench-vector-cflags-template
CFLAGS-bench-$(1).c += -march=rv64gcv -fno-builtin -fno-tree-vectorize \
  -Wno-missing-prototypes -Wno-undef
endef

define riscv32-bench-vector-cflags-template
CFLAGS-bench-$(1).c += -march=rv32gcv -fno-builtin -fno-tree-vectorize \
  -Wno-missing-prototypes -Wno-undef
endef

ifeq ($(config-machine),riscv64)
$(foreach b,$(bench-libmvec), $(eval $(call riscv64-bench-vector-cflags-template,$(b))))
endif

ifeq ($(config-machine),riscv32)
$(foreach b,$(bench-libmvec), $(eval $(call riscv32-bench-vector-cflags-template,$(b))))
endif

ifneq ($(multi-arch),no)
ifeq ($(subdir)$(build-mathvec),mathyes)

tests-special += $(objpfx)tst-bench-libmvec-rvv.out
$(objpfx)tst-bench-libmvec-rvv.out: $(bench-libmvec-gen-deps) \
  $(..)sysdeps/riscv/rvd/scripts/tst-bench-libmvec-rvv.py
	$(PYTHON) $(..)sysdeps/riscv/rvd/scripts/tst-bench-libmvec-rvv.py > $@ 2>&1; \
	$(evaluate-test)

ifneq ($(have-test-clang),yes)

tests += \
  $(libmvec-abi-func-tests)     \

endif

endif

ifeq ($(subdir),benchtests)

ifeq ($(build-mathvec),yes)

bench-libmvec := $(bench-libmvec-float) $(bench-libmvec-double)

endif

endif

endif

endif
