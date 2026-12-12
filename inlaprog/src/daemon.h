#ifndef INLA_DAEMON_PROTO_H
#       define INLA_DAEMON_PROTO_H

#       include <stdint.h>
#       include <stdbool.h>
#       include <stddef.h>
#       include <stdio.h>
#       include <unistd.h>
#       include <errno.h>

#       define IDLE_TIMEOUT_SEC 300			       // Daemon exits after 5 minutes of inactivity
#       define MAX_PAYLOAD      262144			       // 256 KB max for cwd + env + argv combined
#       define MAX_ITEMS        4096			       // Max combined env vars + CLI args
#       define IO_BUF_SIZE      8192

#       include "get-home.h"

static inline void get_socket_path(char *buf, size_t len)
{
	const char *home = inla_get_home_dir();
	snprintf(buf, len, "%s/.inla_daemon_%u.sock", (home ? home : "/tmp"), (unsigned int) getuid());
}

static inline bool write_all(int fd, const void *buf, size_t count)
{
	const char *p = (const char *) buf;
	while (count > 0) {
		ssize_t n = write(fd, p, count);
		if (n < 0) {
			if (errno == EINTR)
				continue;
			return false;
		}
		p += n;
		count -= n;
	}
	return true;
}

static inline bool read_exact(int fd, void *buf, size_t count)
{
	char *p = (char *) buf;
	while (count > 0) {
		ssize_t n = read(fd, p, count);
		if (n <= 0) {
			if (n < 0 && errno == EINTR)
				continue;
			return false;
		}
		p += n;
		count -= n;
	}
	return true;
}

#endif							       // INLA_DAEMON_PROTO_H
