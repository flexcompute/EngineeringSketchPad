#include <cstdio>
#include <cstring>

#include "egads.h"
#include <Standard_Version.hxx>

// Fails when the staged OpenCASCADE headers and the libegads.so beside them disagree.
int main(int argc, char* argv[]) {
    int major, minor;
    const char* occRevision;
    EG_revision(&major, &minor, &occRevision);
    printf(" EGADS %d.%02d %s, headers OpenCASCADE %s\n", major, minor, occRevision,
           OCC_VERSION_COMPLETE);
    return std::strstr(occRevision, OCC_VERSION_COMPLETE) ? 0 : 1;
}
