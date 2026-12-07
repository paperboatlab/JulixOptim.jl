# Just enough of Wasmtime's C API (48.0.11, the version paperboat-station runs) to run optimization.wasm: an engine
# with the station engine's config (paperboat's src/lib/module_cache_wasmtime.cpp), WASI for its stdout and stderr,
# and calls of its exported functions with i32 arguments. The struct sizes are Wasmtime 48's, on 64-bit platforms.

using Libdl

const LIB = Ref{Ptr{Cvoid}}(C_NULL)
const SYMS = Dict{Symbol,Ptr{Cvoid}}()

function sym(name::Symbol)
    get!(SYMS, name) do
        Libdl.dlsym(LIB[], name)
    end
end

macro wt(name, ret, argtypes, args...)
    quote
        ccall(sym($(QuoteNode(name))), $(esc(ret)), $(esc(argtypes)), $(map(esc, args)...))
    end
end

struct ByteVec  # wasm_byte_vec_t: wasm_name_t, wasm_message_t
    size::Csize_t
    data::Ptr{UInt8}
end

struct Val  # wasmtime_val_t: a kind, then its value at offset 8 (32 bytes)
    kind::UInt8
    pad::NTuple{7,UInt8}
    of::UInt64
    rest::NTuple{2,UInt64}
end
i32(v::Integer) = Val(0x00, ntuple(_ -> 0x00, 7), UInt64(UInt32(v)), (0, 0))
value(v::Val) = Int64(v.of % UInt32)

const Extern = NTuple{32,UInt8}  # wasmtime_extern_t: kind (0 func, 3 memory), then the item at offset 8
const Func = NTuple{16,UInt8}    # wasmtime_func_t
const Memory = NTuple{24,UInt8}  # wasmtime_memory_t
const Instance = NTuple{16,UInt8}

function take_message(f)
    v = Ref(ByteVec(0, C_NULL))
    f(v)
    s = unsafe_string(v[].data, v[].size)
    @wt wasm_byte_vec_delete Cvoid (Ptr{ByteVec},) v
    return s
end

function check(err::Ptr{Cvoid}, trap::Ptr{Cvoid}=C_NULL)
    if err != C_NULL
        msg = take_message(v -> (@wt wasmtime_error_message Cvoid (Ptr{Cvoid}, Ptr{ByteVec}) err v))
        @wt wasmtime_error_delete Cvoid (Ptr{Cvoid},) err
        error("Wasmtime: " * msg)
    end
    if trap != C_NULL
        msg = take_message(v -> (@wt wasm_trap_message Cvoid (Ptr{Cvoid}, Ptr{ByteVec}) trap v))
        @wt wasm_trap_delete Cvoid (Ptr{Cvoid},) trap
        error("optimization.wasm trapped: " * msg)
    end
end

"""One instance of a WASI reactor module, with its exports by name."""
mutable struct Instance_
    engine::Ptr{Cvoid}
    store::Ptr{Cvoid}
    ctx::Ptr{Cvoid}
    funcs::Dict{String,Func}
    memory::Memory
end

function station_engine()
    config = @wt wasm_config_new Ptr{Cvoid} ()
    @wt wasmtime_config_wasm_relaxed_simd_set Cvoid (Ptr{Cvoid}, Bool) config false
    @wt wasmtime_config_wasm_relaxed_simd_deterministic_set Cvoid (Ptr{Cvoid}, Bool) config true
    @wt wasmtime_config_wasm_threads_set Cvoid (Ptr{Cvoid}, Bool) config false
    @wt wasmtime_config_shared_memory_set Cvoid (Ptr{Cvoid}, Bool) config false
    @wt wasmtime_config_wasm_simd_set Cvoid (Ptr{Cvoid}, Bool) config true
    @wt wasmtime_config_cranelift_nan_canonicalization_set Cvoid (Ptr{Cvoid}, Bool) config false
    @wt wasmtime_config_wasm_exceptions_set Cvoid (Ptr{Cvoid}, Bool) config true
    engine = @wt wasm_engine_new_with_config Ptr{Cvoid} (Ptr{Cvoid},) config  # takes the config
    engine == C_NULL && error("Wasmtime refused the station engine's config")
    return engine
end

function instantiate(lib::AbstractString, wasm::Vector{UInt8}, names::Vector{String})
    LIB[] == C_NULL && (LIB[] = Libdl.dlopen(lib))
    engine = station_engine()
    mod = Ref{Ptr{Cvoid}}(C_NULL)
    check(@wt wasmtime_module_new Ptr{Cvoid} (Ptr{Cvoid}, Ptr{UInt8}, Csize_t, Ptr{Ptr{Cvoid}}) engine wasm length(wasm) mod)
    store = @wt wasmtime_store_new Ptr{Cvoid} (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}) engine C_NULL C_NULL
    ctx = @wt wasmtime_store_context Ptr{Cvoid} (Ptr{Cvoid},) store
    wasi = @wt wasi_config_new Ptr{Cvoid} ()
    @wt wasi_config_inherit_stdout Cvoid (Ptr{Cvoid},) wasi
    @wt wasi_config_inherit_stderr Cvoid (Ptr{Cvoid},) wasi
    check(@wt wasmtime_context_set_wasi Ptr{Cvoid} (Ptr{Cvoid}, Ptr{Cvoid}) ctx wasi)  # takes the config
    linker = @wt wasmtime_linker_new Ptr{Cvoid} (Ptr{Cvoid},) engine
    check(@wt wasmtime_linker_define_wasi Ptr{Cvoid} (Ptr{Cvoid},) linker)
    inst = Ref{Instance}(ntuple(_ -> 0x00, 16))
    trap = Ref{Ptr{Cvoid}}(C_NULL)
    err = @wt wasmtime_linker_instantiate Ptr{Cvoid} (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Instance}, Ptr{Ptr{Cvoid}}) linker ctx mod[] inst trap
    @wt wasmtime_linker_delete Cvoid (Ptr{Cvoid},) linker
    @wt wasmtime_module_delete Cvoid (Ptr{Cvoid},) mod[]
    check(err, trap[])
    export_item(name, kind) = begin
        item = Ref{Extern}(ntuple(_ -> 0x00, 32))
        found = @wt wasmtime_instance_export_get Bool (Ptr{Cvoid}, Ptr{Instance}, Ptr{UInt8}, Csize_t, Ptr{Extern}) ctx inst name sizeof(name) item
        found && item[][1] == kind || error("optimization.wasm has no export $name")
        item[]
    end
    funcs = Dict(n => Func(export_item(n, 0x00)[9:24]) for n in names)
    memory = Memory(export_item("memory", 0x03)[9:32])
    it = Instance_(engine, store, ctx, funcs, memory)
    finalizer(it) do it
        @wt wasmtime_store_delete Cvoid (Ptr{Cvoid},) it.store
        @wt wasm_engine_delete Cvoid (Ptr{Cvoid},) it.engine
    end
    return it
end

"""Call the export `name` with i32 arguments; its i32 result, or nothing."""
function call(it::Instance_, name::String, args::Integer...; results::Int=1)
    f = Ref(it.funcs[name])
    a = Val[i32(x) for x in args]
    r = Vector{Val}(undef, results)
    trap = Ref{Ptr{Cvoid}}(C_NULL)
    err = GC.@preserve a r @wt wasmtime_func_call Ptr{Cvoid} (Ptr{Cvoid}, Ptr{Func}, Ptr{Val}, Csize_t, Ptr{Val}, Csize_t, Ptr{Ptr{Cvoid}}) it.ctx f a length(a) r results trap
    check(err, trap[])
    return results == 0 ? nothing : value(r[1])
end

memory_base(it::Instance_) = @wt wasmtime_memory_data Ptr{UInt8} (Ptr{Cvoid}, Ptr{Memory}) it.ctx Ref(it.memory)
