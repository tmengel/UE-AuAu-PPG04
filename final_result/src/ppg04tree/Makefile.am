AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(PPG04_RHO_INSTALL)/include \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(PPG04_RHO_INSTALL)/lib \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64 \
  -L$(ROOTSYS)/lib

pkginclude_HEADERS = \
  PPG04HijingMixv1.h \
  PPG04SyncCopyv1.h \
  PPG04Treev1.h

lib_LTLIBRARIES = \
  libppg04tree.la

libppg04tree_la_SOURCES = \
  PPG04HijingMixv1.cc \
  PPG04SyncCopyv1.cc \
  PPG04Treev1.cc

libppg04tree_la_LIBADD = \
  -lSubsysReco \
  -lcalo_io \
  -lcalotrigger_io \
  -lcentrality_io \
  -leventplaneinfo_io \
  -lffaobjects \
  -lffarawobjects \
  -lfun4all \
  -lglobalvertex_io \
  -ljetbackground_io \
  -ljetbase \
  -lmbd_io \
  -lphool \
  -lzdcinfo_io

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD   = libppg04tree.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
