// linux and mac only

#if !defined(_GNU_SOURCE)
#       define _GNU_SOURCE 1
#endif

#include "daemon.h"
#include <sys/socket.h>
#include <sys/un.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <sys/file.h>
#include <pthread.h>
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

	// Warm up (MKL) BLAS (loads AVX2/AVX-512 GEMM kernels)
	double a[4] = { 2.0, 1.0, 1.0, 2.0 };
	double b[4] = { 1.0, 0.0, 0.0, 1.0 };
	double c[4] = { 0.0, 0.0, 0.0, 0.0 };
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, 2, 2, 2, 1.0, a, 2, b, 2, 0.0, c, 2);

	// Warm up (MKL) LAPACK
	double spd[4] = { 4.0, 1.0, 1.0, 4.0 };
	int two = 2, info = 0;
	dpotrf_("U", &two, spd, &two, &info, F_ONE);

	// Warm up sTiles
	int sTiles_small_test(int);
	if (sTiles_small_test(0) != 0) {
		Assert(0 && "sTiles_small_test failed");
	}
	// Warm up libcrypto if using
	GMRFLib_SHA256_test();

	inla_helper_init_cache(0);
}

typedef struct {
	int client_fd;
	uint32_t stream_flag;				       // 0 for stdout, FRAME_STDERR_BIT for stderr
} stream_cookie_t;

static pthread_mutex_t g_sock_write_lock = PTHREAD_MUTEX_INITIALIZER;

// Thread-safe framed stdio write hook: preserves exact interleaving and routes stdout vs stderr
static ssize_t framed_sock_write(void *cookie, const char *buf, size_t size)
{
	if (size == 0)
		return 0;
	stream_cookie_t *sc = (stream_cookie_t *) cookie;
	const char *p = buf;
	size_t rem = size;

	pthread_mutex_lock(&g_sock_write_lock);
	while (rem > 0) {
		uint32_t chunk = (rem > FRAME_LEN_MASK) ? FRAME_LEN_MASK : (uint32_t) rem;
		uint32_t hdr = sc->stream_flag | chunk;
		if (!write_all(sc->client_fd, &hdr, sizeof(hdr)) || !write_all(sc->client_fd, p, chunk)) {
			pthread_mutex_unlock(&g_sock_write_lock);
			return -1;
		}
		p += chunk;
		rem -= chunk;
	}
	pthread_mutex_unlock(&g_sock_write_lock);
	return (ssize_t) size;
}

// Background thread in worker: monitors client socket for forwarded signals or abrupt disconnect
static void *signal_watcher_thread(void *arg)
{
	int client_fd = *(int *) arg;
	uint8_t sig_byte = 0;
	while (1) {
		ssize_t n = read(client_fd, &sig_byte, 1);
		if (n == 1) {
			int sig = (int) sig_byte;
			if (sig == SIGINT || sig == SIGTERM || sig == SIGHUP || sig == SIGQUIT) {
				kill(getpid(), sig);
			}
		} else if (n == 0) {
			// Client disconnected unexpectedly (e.g., SIGKILL on client) -> terminate worker
			kill(getpid(), SIGTERM);
			break;
		} else if (errno != EINTR) {
			break;
		}
	}
	return NULL;
}

// Single-fork worker: executes main_inla() with zero extra processes
static void run_worker(int client_fd)
{
	// Put worker in its own process group so signals forwarded to it don't affect the main daemon
	setpgid(0, 0);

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

	// Start signal watcher thread to forward SIGINT/SIGTERM/SIGHUP/SIGQUIT from client
	pthread_t watcher_tid;
	if (pthread_create(&watcher_tid, NULL, signal_watcher_thread, &client_fd) == 0) {
		pthread_detach(watcher_tid);
	}
	// 4. Intercept C stdio (stdout & stderr) with separate stream tags
	// stdout uses line buffering (_IOLBF) so progress prints immediately and stays in order with stderr;
	// stderr uses unbuffered (_IONBF) matching standard POSIX semantics.
	static stream_cookie_t out_cookie;
	static stream_cookie_t err_cookie;
	out_cookie.client_fd = client_fd;
	out_cookie.stream_flag = 0;
	err_cookie.client_fd = client_fd;
	err_cookie.stream_flag = FRAME_STDERR_BIT;

	char *out_buf = (char *) malloc(8192);

#if defined(__linux__)
	cookie_io_functions_t io_funcs = { NULL, framed_sock_write, NULL, NULL };
	FILE *framed_out = fopencookie(&out_cookie, "w", io_funcs);
	FILE *framed_err = fopencookie(&err_cookie, "w", io_funcs);
	if (framed_out && framed_err) {
		setvbuf(framed_out, out_buf, out_buf ? _IOLBF : _IONBF, out_buf ? 8192 : 0);
		setvbuf(framed_err, NULL, _IONBF, 0);
		stdout = framed_out;
		stderr = framed_err;
	}
#elif defined(__APPLE__)
	FILE *framed_out = funopen(&out_cookie, NULL, (int (*)(void *, const char *, int)) framed_sock_write, NULL, NULL);
	FILE *framed_err = funopen(&err_cookie, NULL, (int (*)(void *, const char *, int)) framed_sock_write, NULL, NULL);
	if (framed_out && framed_err) {
		setvbuf(framed_out, out_buf, out_buf ? _IOLBF : _IONBF, out_buf ? 8192 : 0);
		setvbuf(framed_err, NULL, _IONBF, 0);
		stdout = framed_out;
		stderr = framed_err;
	}
#endif

	// 5. Run main_inla() directly in this single forked worker
	int ret = main_inla(argc, argv);
	fflush(stdout);
	fflush(stderr);

	// 6. Send FRAME_TAG_EXIT end-of-stream header + exact exit code to inla_client
	pthread_mutex_lock(&g_sock_write_lock);
	int32_t exit_code = (int32_t) ret;
	uint32_t exit_hdr = FRAME_TAG_EXIT;
	write_all(client_fd, &exit_hdr, sizeof(exit_hdr));
	write_all(client_fd, &exit_code, sizeof(exit_code));
	pthread_mutex_unlock(&g_sock_write_lock);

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

// suppress the warning:
// src/daemon.c: In function ‘run_inla_daemon_server’:
// src/daemon.c:268:17: warning: ‘strncpy’ output may be truncated copying 107 bytes from a string of length 107 [-Wstringop-truncation]
//                  strncpy(addr.sun_path, sock_path, sizeof(addr.sun_path) - 1);
//                  ^~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wstringop-truncation"
int run_inla_daemon_server(void)
{
	struct sigaction sa;
	memset(&sa, 0, sizeof(sa));
	sa.sa_handler = sigchld_handler;
	sa.sa_flags = SA_RESTART | SA_NOCLDSTOP;
	sigaction(SIGCHLD, &sa, NULL);
	signal(SIGPIPE, SIG_IGN);

	char sock_path[sizeof(((struct sockaddr_un *) 0)->sun_path)];
	get_socket_path(sock_path, sizeof(sock_path));

	// Inherit pre-bound socket on FD 3 from inla_client, or bind our own if launched manually
	int server_fd = 3;
	struct stat st;
	if (fstat(server_fd, &st) < 0 || !S_ISSOCK(st.st_mode)) {
		char lock_path[sizeof(sock_path) + 8];
		snprintf(lock_path, sizeof(lock_path), "%s.lock", sock_path);

		mode_t old_umask = umask(0077);
		int lock_fd = open(lock_path, O_CREAT | O_RDWR, 0600);
		umask(old_umask);

		if (lock_fd >= 0) {
			flock(lock_fd, LOCK_EX);
		}

		unlink(sock_path);
		server_fd = socket(AF_UNIX, SOCK_STREAM, 0);
		struct sockaddr_un addr;
		memset(&addr, 0, sizeof(addr));
		addr.sun_family = AF_UNIX;
		strncpy(addr.sun_path, sock_path, sizeof(addr.sun_path) - 1);
		old_umask = umask(0077);
		int bound = bind(server_fd, (struct sockaddr *) &addr, sizeof(addr));
		umask(old_umask);
		int listening = (bound == 0) ? listen(server_fd, 64) : -1;

		if (lock_fd >= 0) {
			flock(lock_fd, LOCK_UN);
			close(lock_fd);
		}

		if (bound < 0 || listening < 0) {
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

#pragma GCC diagnostic pop
