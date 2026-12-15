#include <fcntl.h>
#include <limits.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <sys/un.h>

#include "daemon.h"

extern char **environ;

// Path to the full INLA executable compiled with daemon.c
#ifndef INLA_DAEMON_BIN
#       define INLA_DAEMON_BIN "/home/hrue/bin/inla.mkl.work"
#endif

static volatile sig_atomic_t g_caught_sig = 0;

static void forward_sig_handler(int sig)
{
	g_caught_sig = sig;
}

static bool append_str(char *payload, size_t *offset, const char *s)
{
	size_t len = strlen(s) + 1;
	if (*offset + len > MAX_PAYLOAD) {
		return false;
	}
	memcpy(payload + *offset, s, len);
	*offset += len;
	return true;
}

static int try_connect(const char *sock_path)
{
	int sock = socket(AF_UNIX, SOCK_STREAM, 0);
	if (sock < 0)
		return -1;

	struct sockaddr_un addr;
	memset(&addr, 0, sizeof(addr));
	addr.sun_family = AF_UNIX;
	strncpy(addr.sun_path, sock_path, sizeof(addr.sun_path) - 1);

	if (connect(sock, (struct sockaddr *) &addr, sizeof(addr)) == 0) {
		return sock;
	}
	close(sock);
	return -1;
}

int main(int argc, char *argv[])
{
	signal(SIGPIPE, SIG_IGN);

	// Catch termination/interrupt signals (without SA_RESTART) so we can forward them to the worker
	struct sigaction sa;
	memset(&sa, 0, sizeof(sa));
	sa.sa_handler = forward_sig_handler;
	sa.sa_flags = 0;
	sigaction(SIGINT, &sa, NULL);
	sigaction(SIGTERM, &sa, NULL);
	sigaction(SIGHUP, &sa, NULL);
	sigaction(SIGQUIT, &sa, NULL);

	char sock_path[sizeof(((struct sockaddr_un *) 0)->sun_path)];
	get_socket_path(sock_path, sizeof(sock_path));
	int sock = try_connect(sock_path);

	// If daemon is not running, boot the heavy binary once in the background
	if (sock < 0) {
		char lock_path[sizeof(sock_path) + 8];
		snprintf(lock_path, sizeof(lock_path), "%s.lock", sock_path);

		mode_t old_umask = umask(0077);
		int lock_fd = open(lock_path, O_CREAT | O_RDWR, 0600);
		umask(old_umask);

		if (lock_fd >= 0) {
			flock(lock_fd, LOCK_EX);
		}
		// Re-check in case another concurrent client just started the daemon
		sock = try_connect(sock_path);
		if (sock < 0) {
			unlink(sock_path);

			int server_fd = socket(AF_UNIX, SOCK_STREAM, 0);
			struct sockaddr_un addr;
			memset(&addr, 0, sizeof(addr));
			addr.sun_family = AF_UNIX;
			strncpy(addr.sun_path, sock_path, sizeof(addr.sun_path) - 1);

			old_umask = umask(0077);
			int bound = bind(server_fd, (struct sockaddr *) &addr, sizeof(addr));
			umask(old_umask);

			if (bound == 0 && listen(server_fd, 64) == 0) {
				pid_t pid = fork();
				if (pid == 0) {
					if (lock_fd >= 0) {
						close(lock_fd);
					}
					setsid();
					// Pass the bound listening socket on FD 3 to the daemon binary
					if (server_fd != 3) {
						dup2(server_fd, 3);
						close(server_fd);
					}
					// Ensure FD 3 stays open across execv()
					int flags = fcntl(3, F_GETFD);
					if (flags >= 0) {
						fcntl(3, F_SETFD, flags & ~FD_CLOEXEC);
					}
					const char *daemon_bin = getenv("INLA_DAEMON_BIN");
					if (!daemon_bin || !*daemon_bin) {
						daemon_bin = INLA_DAEMON_BIN;
					}
					char *daemon_argv[] = { (char *) daemon_bin, (char *) "--daemon", NULL };
					execv(daemon_bin, daemon_argv);
					perror("execv failed for INLA_DAEMON_BIN");
					_exit(EXIT_FAILURE);
				}
			}
			close(server_fd);

			sock = try_connect(sock_path);
		}

		if (lock_fd >= 0) {
			flock(lock_fd, LOCK_UN);
			close(lock_fd);
		}

		if (sock < 0) {
			perror("Failed to connect to background daemon");
			return 1;
		}
	}
	// Serialize [cwd\0] [env...\0\0] [argv...\0]
	char cwd[PATH_MAX];
	if (!getcwd(cwd, sizeof(cwd)))
		strcpy(cwd, "/");

	char *payload = (char *) malloc(MAX_PAYLOAD);
	if (!payload) {
		close(sock);
		return 1;
	}

	size_t offset = 0;
	if (!append_str(payload, &offset, cwd)) {
		free(payload);
		close(sock);
		return 1;
	}
	for (char **e = environ; *e != NULL; e++) {
		if (!append_str(payload, &offset, *e))
			break;
	}
	if (!append_str(payload, &offset, "")) {
		free(payload);
		close(sock);
		return 1;
	}
	for (int i = 0; i < argc; i++) {
		if (!append_str(payload, &offset, argv[i])) {
			free(payload);
			close(sock);
			return 1;
		}
	}

	uint32_t total_len = (uint32_t) offset;
	if (!write_all(sock, &total_len, sizeof(total_len)) || !write_all(sock, payload, total_len)) {
		perror("Failed to send request");
		free(payload);
		close(sock);
		return 1;
	}
	free(payload);
	// Keep write side open so we can forward caught signals (1-byte signal number) to the worker

	// Read framed stdout/stderr chunks until FRAME_TAG_EXIT signals exact exit code
	char io_buf[IO_BUF_SIZE];
	int32_t exit_code = EXIT_SUCCESS;
	while (1) {
		if (g_caught_sig != 0) {
			uint8_t sig_byte = (uint8_t) g_caught_sig;
			g_caught_sig = 0;
			ssize_t w = write(sock, &sig_byte, 1);
			(void) w;
		}

		uint32_t hdr = 0;
		char *hp = (char *) &hdr;
		size_t hrem = sizeof(hdr);
		bool h_ok = true;
		while (hrem > 0) {
			ssize_t n = read(sock, hp, hrem);
			if (n > 0) {
				hp += n;
				hrem -= (size_t) n;
			} else if (n < 0 && errno == EINTR) {
				if (g_caught_sig != 0) {
					uint8_t sig_byte = (uint8_t) g_caught_sig;
					g_caught_sig = 0;
					ssize_t w = write(sock, &sig_byte, 1);
					(void) w;
				}
			} else {
				h_ok = false;
				break;
			}
		}
		if (!h_ok) {
			break;
		}

		if (hdr == FRAME_TAG_EXIT) {
			read_exact(sock, &exit_code, sizeof(exit_code));
			break;
		}

		int target_fd = (hdr & FRAME_STDERR_BIT) ? STDERR_FILENO : STDOUT_FILENO;
		uint32_t chunk_len = hdr & FRAME_LEN_MASK;

		while (chunk_len > 0) {
			size_t to_read = chunk_len < sizeof(io_buf) ? chunk_len : sizeof(io_buf);
			if (!read_exact(sock, io_buf, to_read))
				break;
			write_all(target_fd, io_buf, to_read);
			chunk_len -= (uint32_t) to_read;
		}
	}

	close(sock);
	return (int) exit_code;
}
