from ctypes import CDLL, POINTER, byref, c_size_t, c_void_p, c_uint, c_int, c_char_p, c_double, c_uint64, c_ssize_t, create_string_buffer, sizeof

CL = CDLL("libOpenCL.so.1")
P = c_void_p
U = c_uint
Z = c_size_t
I = c_int
bits = c_uint64

def bind(name, result, *args):
    function = getattr(CL, name)
    function.restype = result
    function.argtypes = args
    return function

check_platform = bind("clGetPlatformIDs", I, U, POINTER(P), POINTER(U))
platform_info = bind("clGetPlatformInfo", I, P, U, Z, P, POINTER(Z))
check_device = bind("clGetDeviceIDs", I, P, bits, U, POINTER(P), POINTER(U))
device_info = bind("clGetDeviceInfo", I, P, U, Z, P, POINTER(Z))
create_context = bind("clCreateContext", P, POINTER(c_ssize_t), U, POINTER(P), P, P, POINTER(I))
create_queue = bind("clCreateCommandQueue", P, P, P, bits, POINTER(I))
make_program = bind("clCreateProgramWithSource", P, P, U, POINTER(c_char_p), POINTER(Z), POINTER(I))
build_program = bind("clBuildProgram", I, P, U, POINTER(P), c_char_p, P, P)
build_info = bind("clGetProgramBuildInfo", I, P, P, U, Z, P, POINTER(Z))
get_kernel = bind("clCreateKernel", P, P, c_char_p, POINTER(I))
create_buffer = bind("clCreateBuffer", P, P, bits, Z, P, POINTER(I))
set_arg = bind("clSetKernelArg", I, P, U, Z, P)
enqueue_nd = bind("clEnqueueNDRangeKernel", I, P, P, U, POINTER(Z), POINTER(Z), POINTER(Z), U, P, P)
read_buffer = bind("clEnqueueReadBuffer", I, P, P, U, Z, Z, P, U, P, P)
finish = bind("clFinish", I, P)

def ok(err, operation):
    if err != 0:
        raise RuntimeError(f"{operation}: OpenCL error {err}")

def string_info(query, handle, code):
    size = Z()
    ok(query(handle, code, 0, None, byref(size)), "OpenCL info size")
    buffer = create_string_buffer(size.value)
    ok(query(handle, code, size, buffer, None), "OpenCL info")
    return buffer.value.decode()

def select_device():
    count = U()
    ok(check_platform(0, None, byref(count)), "platform count")
    platforms = (P * count.value)()
    ok(check_platform(count, platforms, None), "platforms")
    for platform in platforms:
        if string_info(platform_info, platform, 0x0902) != "Portable Computing Language":
            continue
        count = U()
        if check_device(platform, 2, 0, None, byref(count)) != 0:
            continue
        devices = (P * count.value)()
        ok(check_device(platform, 2, count, devices, None), "CPU devices")
        for device in devices:
            name = string_info(device_info, device, 0x102B)
            extensions = string_info(device_info, device, 0x1030).split()
            if "cl_khr_fp64" in extensions:
                return platform, device, name
    raise RuntimeError("No PoCL CPU device with FP64. Install pocl-opencl-icd.")

class OpenCL:
    def __init__(self):
        platform, self.device, self.name = select_device()
        props = (c_ssize_t * 3)(0x1084, platform, 0)
        err = I()
        self.context = create_context(props, 1, byref(P(self.device)), None, None, byref(err))
        ok(err.value, "context")
        self.queue = create_queue(self.context, self.device, 0, byref(err))
        ok(err.value, "queue")

    def kernel(self, file, name):
        source = file.read_bytes()
        err = I()
        program = make_program(self.context, 1, byref(c_char_p(source)), byref(Z(len(source))), byref(err))
        ok(err.value, "create program")
        code = build_program(program, 1, byref(P(self.device)), None, None, None)
        if code:
            size = Z()
            build_info(program, self.device, 0x1183, 0, None, byref(size))
            log = create_string_buffer(size.value)
            build_info(program, self.device, 0x1183, size, log, None)
            print(log.value.decode(errors="replace"))
            ok(code, "build program")
        kernel = get_kernel(program, name.encode(), byref(err))
        ok(err.value, "create kernel")
        return kernel

    def buffer(self, data, readonly=False):
        err = I()
        buffer = create_buffer(self.context, (4 if readonly else 1) | 32, data.nbytes, data.ctypes.data, byref(err))
        ok(err.value, "allocate buffer")
        return P(buffer)

    def transfer(self, operation, buffer, array):
        ok(operation(self.queue, buffer, 1, 0, array.nbytes, array.ctypes.data, 0, None, None), "transfer")

    def run(self, kernel, global_size, local_size=None):
        local = None if local_size is None else byref(Z(local_size))
        ok(enqueue_nd(self.queue, kernel, 1, None, byref(Z(global_size)), local, 0, None, None), "kernel dispatch")
        # The upstream VelocityVerletCL finishes the queue after each of its two dispatches.
        ok(finish(self.queue), "queue completion")

def put(kernel, index, value):
    if isinstance(value, tuple):
        ok(set_arg(kernel, index, value[0], None), "local kernel argument")
    else:
        ok(set_arg(kernel, index, sizeof(value), byref(value)), "kernel argument")


