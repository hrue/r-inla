#ifndef INLA_DAEMON_PROTO_H
#       define INLA_DAEMON_PROTO_H

#       include <errno.h>
#       include <stdbool.h>
#       include <stddef.h>
#       include <stdint.h>
#       include <stdio.h>
#       include <unistd.h>

#       define IDLE_TIMEOUT_SEC 300			       // Daemon exits after 5 minutes of inactivity
#       define MAX_PAYLOAD      262144			       // 256 KB max for cwd + env + argv combined
#       define MAX_ITEMS        4096			       // Max combined env vars + CLI args
#       define IO_BUF_SIZE      8192

// Frame tags sent over the socket from worker -> client
// High bit distinguishes stderr from stdout; 0xFFFFFFFF signals end-of-stream + exit code
#       define FRAME_TAG_EXIT   0xFFFFFFFFU
#       define FRAME_STDERR_BIT 0x80000000U
#       define FRAME_LEN_MASK   0x7FFFFFFFU

static inline void get_socket_path(char *buf, size_t len)
{
	snprintf(buf, len, "/tmp/.inlad_%u", (unsigned int) getuid());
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
