ifeq ($(subdir),string)
sysdep_routines += \
  memccpy \
  memccpy-generic \
  memccpy-vector \
  memchr \
  memchr-generic \
  memchr-vector \
  memcmp \
  memcmp-generic \
  memcmp-vector \
  memcmpeq \
  memcmpeq-generic \
  memcmpeq-vector \
  mempcpy \
  mempcpy-generic \
  mempcpy-vector \
  memcpy \
  memcpy-generic \
  memcpy-c908 \
  memcpy-spacemit-x60 \
  memcpy-vector \
  memcpy_noalignment \
  memmove \
  memmove-c908 \
  memmove-spacemit-x60 \
  memmove-generic \
  memmove-vector \
  rawmemchr \
  rawmemchr-generic \
  rawmemchr-vector \
  memrchr \
  memrchr-generic \
  memrchr-vector \
  memset \
  memset-generic \
  memset-c908 \
  memset-spacemit-x60 \
  memset-vector \
  stpncpy \
  stpncpy-generic \
  stpncpy-vector \
  strcasecmp \
  strcasecmp-ascii-vector \
  strcasecmp-generic \
  strcasecmp-vector \
  strcasecmp_l \
  strcasecmp_l-generic \
  strcasecmp_l-vector \
  strcat \
  strcat-generic \
  strcat-vector \
  strchr \
  strchr-generic \
  strchr-vector \
  strchrnul \
  strchrnul-generic \
  strchrnul-vector \
  strcspn \
  strcspn-generic \
  strcspn-vector \
  strcmp \
  strcmp-generic \
  strcmp-vector \
  strcpy \
  strcpy-generic \
  strcpy-spacemit-x60 \
  strcpy-c908 \
  strcpy-vector \
  strstr \
  strstr-vector \
  strlen \
  strlen-generic \
  strlen-vector \
  strncat \
  strncat-generic \
  strncat-vector \
  strncmp \
  strncmp-generic \
  strncmp-vector \
  strncase \
  strncase-ascii-vector \
  strncase-generic \
  strncase-vector \
  strncase_l \
  strncase_l-generic \
  strncase_l-vector \
  strncpy \
  strncpy-generic \
  strncpy-vector \
  strnlen \
  strnlen-generic \
  strnlen-vector \
  strpbrk \
  strpbrk-generic \
  strpbrk-vector \
  strrchr \
  strrchr-generic \
  strrchr-vector \
  strspn \
  strspn-generic \
  strspn-vector \
  strstr-generic \
  # sysdep_routines

# Called during static library initialization, so turn stack-protection
# off for non-shared builds.
CFLAGS-memset-generic.o = $(no-stack-protector)
CFLAGS-memset-generic.op = $(no-stack-protector)
CFLAGS-memcpy-generic.o = $(no-stack-protector)
CFLAGS-memcpy-generic.op = $(no-stack-protector)
CFLAGS-strlen-generic.o = $(no-stack-protector)
CFLAGS-strlen-generic.op = $(no-stack-protector)

CFLAGS-memcpy_noalignment.c += -mno-strict-align
endif
