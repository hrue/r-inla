#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#       include <windows.h>
#else
#       include <pwd.h>
#       include <unistd.h>
#endif

#include "get-home.h"

const char *inla_get_home_dir(void)
{
#ifdef _WIN32
	const char *home = getenv("USERPROFILE");
	if (home && home[0] != '\0') {
		return home;
	}

	const char *drive = getenv("HOMEDRIVE");
	const char *path = getenv("HOMEPATH");
	if (drive && path && drive[0] != '\0' && path[0] != '\0') {
		static char combined[MAX_PATH];
		snprintf(combined, sizeof(combined), "%s%s", drive, path);
		return combined;
	}
	return NULL;
#else
	const char *home = getenv("HOME");
	if (home && home[0] != '\0') {
		return home;
	}
	struct passwd *pw = getpwuid(getuid());
	if (pw && pw->pw_dir && pw->pw_dir[0] != '\0') {
		return pw->pw_dir;
	}
	return NULL;
#endif
}
