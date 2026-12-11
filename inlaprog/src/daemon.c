// Link this into the main INLA binary.
// Compile with: gcc -O3 -D_GNU_SOURCE ... inla_daemon.c
//
// In INLA's main():
//   if (argc == 2 && strcmp(argv[1], "--daemon") == 0) return run_inla_daemon_server();

#if !defined(_GNU_SOURCE)
#       define _GNU_SOURCE 1
#endif

#include "daemon.h"
#include <sys/socket.h>
#include <sys/un.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <poll.h>
#include <fcntl.h>
#include <signal.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if __GNUC__ > 7
#       define FORTRAN_CHARLEN_T size_t
#else
#       define FORTRAN_CHARLEN_T int
#endif
#if !defined(F_ONE)
#       define F_ONE (FORTRAN_CHARLEN_T)1
#endif

extern char **environ;
extern int main_inla(int argc, char *argv[]);

// Optional: uncomment if linking MKL/CBLAS to pre-load AVX2/AVX-512 dispatch tables once
// #include <mkl.h>

static int POSSIBLY_UNUSED(debug) = 0;

static void heavy_init(void)
{
	// Keep OpenMP/MKL fork-safe across worker forks
	setenv("KMP_INIT_AT_FORK", "FALSE", 0);

	// 1. Warm up MKL BLAS (loads AVX2/AVX-512 GEMM kernels & MKL memory pools)
	double a[4] = { 2.0, 1.0, 1.0, 2.0 };
	double b[4] = { 1.0, 0.0, 0.0, 1.0 };
	double c[4] = { 0.0, 0.0, 0.0, 0.0 };
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, 2, 2, 2, 1.0, a, 2, b, 2, 0.0, c, 2);

	// 2. Warm up MKL LAPACK Cholesky
	double spd[4] = { 4.0, 1.0, 1.0, 4.0 };
	int two = 2, info = 0;
	dpotrf_("U", &two, spd, &two, &info, F_ONE);

	inla_helper_init_cache();
}

// Custom stdio write hook: frames stdout/stderr writes onto client_fd
// using [uint32_t len][bytes], with large 64KB buffers to minimize syscalls.
static ssize_t framed_sock_write(void *cookie, const char *buf, size_t size)
{
	if (size == 0)
		return 0;
	int client_fd = *(int *) cookie;
	uint32_t chunk_len = (uint32_t) size;
	if (!write_all(client_fd, &chunk_len, sizeof(chunk_len)) || !write_all(client_fd, buf, size)) {
		return -1;
	}
	return (ssize_t) size;
}

// Single-fork worker: executes main_inla() with zero extra processes
static void run_worker(int client_fd)
{
	uint32_t payload_len = 0;
	if (!read_exact(client_fd, &payload_len, sizeof(payload_len)) || payload_len == 0 || payload_len > MAX_PAYLOAD) {
		_exit(1);
	}

	char *payload = (char *) malloc(payload_len);
	if (!payload || !read_exact(client_fd, payload, payload_len)) {
		_exit(1);
	}

	char *p = payload;
	char *end = payload + payload_len;

	// 1. Restore client's Working Directory
	if (p < end) {
		if (chdir(p) != 0) {
			// Ignore if inaccessible
		}
		p += strlen(p) + 1;
	}
	// 2. Restore client's Environment Variables
	char *new_env[MAX_ITEMS];
	int env_count = 0;
	while (p < end && *p != '\0' && env_count < MAX_ITEMS - 1) {
		new_env[env_count++] = p;
		p += strlen(p) + 1;
	}
	new_env[env_count] = NULL;
	environ = new_env;
	if (p < end && *p == '\0')
		p++;

	// Keep fork-safe OpenMP flags active after environ replacement
	setenv("KMP_INIT_AT_FORK", "FALSE", 0);

	// 3. Restore client's argc & argv
	char *argv[MAX_ITEMS];
	int argc = 0;
	while (p < end && argc < MAX_ITEMS - 1) {
		argv[argc++] = p;
		p += strlen(p) + 1;
	}
	argv[argc] = NULL;

	// Prevent child processes spawned inside main_inla() from inheriting client_fd
	fcntl(client_fd, F_SETFD, FD_CLOEXEC);

	// 4. Intercept C stdio (stdout & stderr) with 64KB full buffering (_IOFBF)
	// so thousands of printf/fprintf calls coalesce into ~1-2 socket writes!
	char *out_buf = (char *) malloc(65536);
	char *err_buf = (char *) malloc(65536);

#if defined(__linux__)
	cookie_io_functions_t io_funcs = { NULL, framed_sock_write, NULL, NULL };
	FILE *framed_out = fopencookie(&client_fd, "w", io_funcs);
	FILE *framed_err = fopencookie(&client_fd, "w", io_funcs);
	if (framed_out && framed_err) {
		setvbuf(framed_out, out_buf, out_buf ? _IOFBF : _IOLBF, out_buf ? 65536 : 4096);
		setvbuf(framed_err, err_buf, err_buf ? _IOFBF : _IOLBF, err_buf ? 65536 : 4096);
		stdout = framed_out;
		stderr = framed_err;
	}
#elif defined(__APPLE__)
	FILE *framed_out = funopen(&client_fd, NULL, (int (*)(void *, const char *, int)) framed_sock_write, NULL, NULL);
	FILE *framed_err = funopen(&client_fd, NULL, (int (*)(void *, const char *, int)) framed_sock_write, NULL, NULL);
	if (framed_out && framed_err) {
		setvbuf(framed_out, out_buf, out_buf ? _IOFBF : _IOLBF, out_buf ? 65536 : 4096);
		setvbuf(framed_err, err_buf, err_buf ? _IOFBF : _IOLBF, err_buf ? 65536 : 4096);
		stdout = framed_out;
		stderr = framed_err;
	}
#endif

	// 5. Run main_inla() directly in this single forked worker
	int ret = main_inla(argc, argv);
	fflush(stdout);
	fflush(stderr);

	// 6. Send 0-length end-of-stream header + exact exit code to inla_client
	int32_t exit_code = (int32_t) ret;
	uint32_t zero_hdr = 0;
	write_all(client_fd, &zero_hdr, sizeof(zero_hdr));
	write_all(client_fd, &exit_code, sizeof(exit_code));

	close(client_fd);
	_exit(ret);
}

static void sigchld_handler(int sig)
{
	(void) sig;
	int saved_errno = errno;
	while (waitpid(-1, NULL, WNOHANG) > 0) {
	}
	errno = saved_errno;
}

int run_inla_daemon_server(void)
{
	struct sigaction sa;
	memset(&sa, 0, sizeof(sa));
	sa.sa_handler = sigchld_handler;
	sa.sa_flags = SA_RESTART | SA_NOCLDSTOP;
	sigaction(SIGCHLD, &sa, NULL);
	signal(SIGPIPE, SIG_IGN);

	char sock_path[104];
	get_socket_path(sock_path, sizeof(sock_path));

	// Inherit pre-bound socket on FD 3 from inla_client, or bind our own if launched manually
	int server_fd = 3;
	struct stat st;
	if (fstat(server_fd, &st) < 0 || !S_ISSOCK(st.st_mode)) {
		unlink(sock_path);
		server_fd = socket(AF_UNIX, SOCK_STREAM, 0);
		struct sockaddr_un addr;
		memset(&addr, 0, sizeof(addr));
		addr.sun_family = AF_UNIX;
		strncpy(addr.sun_path, sock_path, sizeof(addr.sun_path) - 1);

		mode_t old_umask = umask(0077);
		int bound = bind(server_fd, (struct sockaddr *) &addr, sizeof(addr));
		umask(old_umask);

		if (bound < 0 || listen(server_fd, 64) < 0) {
			perror("Failed to bind daemon socket");
			return 1;
		}
	}

	heavy_init();

	// Detach stdio to /dev/null
	int devnull = open("/dev/null", O_RDWR);
	if (devnull >= 0) {
		dup2(devnull, STDIN_FILENO);
		dup2(devnull, STDOUT_FILENO);
		dup2(devnull, STDERR_FILENO);
		if (devnull > 2)
			close(devnull);
	}

	struct pollfd pfd;
	pfd.fd = server_fd;
	pfd.events = POLLIN;

	while (1) {
		int ready = poll(&pfd, 1, IDLE_TIMEOUT_SEC * 1000);
		if (ready == 0) {
			unlink(sock_path);
			close(server_fd);
			return 0;
		}
		if (ready < 0) {
			if (errno == EINTR)
				continue;
			break;
		}

		int client_fd = accept(server_fd, NULL, NULL);
		if (client_fd < 0)
			continue;

		// Strictly ONE fork() per request
		pid_t pid = fork();
		if (pid == 0) {
			close(server_fd);
			run_worker(client_fd);
			_exit(1);
		}
		close(client_fd);
	}

	unlink(sock_path);
	close(server_fd);
	return 0;
}
