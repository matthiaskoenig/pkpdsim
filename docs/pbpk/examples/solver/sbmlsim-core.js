// sbmlsim-core 0.111.0, the inline build of its JavaScript host (js/inline.mjs, js/build.mjs).
// Generated, do not edit. MIT, see LICENSE; the WebAssembly modules it runs carry third-party code, see THIRD_PARTY.md.
var sbmlsimCore = (() => {
  var __defProp = Object.defineProperty;
  var __getOwnPropDesc = Object.getOwnPropertyDescriptor;
  var __getOwnPropNames = Object.getOwnPropertyNames;
  var __hasOwnProp = Object.prototype.hasOwnProperty;
  var __export = (target, all) => {
    for (var name in all)
      __defProp(target, name, { get: all[name], enumerable: true });
  };
  var __copyProps = (to, from, except, desc) => {
    if (from && typeof from === "object" || typeof from === "function") {
      for (let key of __getOwnPropNames(from))
        if (!__hasOwnProp.call(to, key) && key !== except)
          __defProp(to, key, { get: () => from[key], enumerable: !(desc = __getOwnPropDesc(from, key)) || desc.enumerable });
    }
    return to;
  };
  var __toCommonJS = (mod) => __copyProps(__defProp({}, "__esModule", { value: true }), mod);

  // inline.mjs
  var inline_exports = {};
  __export(inline_exports, {
    BUNDLE_CONTRACT: () => BUNDLE_CONTRACT,
    CORE_VERSION: () => CORE_VERSION,
    ChaosError: () => ChaosError,
    CompileError: () => CompileError,
    ENGINE: () => ENGINE,
    FIT_PLOTS: () => FIT_PLOTS,
    FigureHandle: () => FigureHandle,
    PetabError: () => PetabError,
    Plot: () => Plot,
    PlotError: () => PlotError,
    RESULTS_CONTRACT: () => RESULTS_CONTRACT,
    ResultsError: () => ResultsError,
    SamplingError: () => SamplingError,
    SensitivityError: () => SensitivityError,
    StatsError: () => StatsError,
    UncertaintyError: () => UncertaintyError,
    WORKER_SOURCE: () => WORKER_SOURCE,
    attachFigure: () => attachFigure,
    blobWorkers: () => blobWorkers,
    boxStats: () => boxStats,
    createChaos: () => createChaos,
    createCompiler: () => createCompiler,
    createFitPlots: () => createFitPlots,
    createInlineEndpoint: () => createInlineEndpoint,
    createPool: () => createPool,
    createRuntime: () => createRuntime,
    createSampling: () => createSampling,
    createSensitivity: () => createSensitivity,
    createStats: () => createStats,
    createUncertainty: () => createUncertainty,
    figureSpec: () => figureSpec,
    formatValue: () => formatValue,
    histogram: () => histogram,
    hydrateFigures: () => hydrateFigures,
    loadPlot: () => loadPlot,
    loadResults: () => loadResults,
    openPetab: () => openPetab,
    saveResults: () => saveResults
  });

  // compile.mjs
  var WORD = 4;
  var Buffers = class {
    /** The exports of the module: `memory`, `allocate` and `deallocate`. */
    #exports;
    /** The name of the module in a message. */
    #name;
    /** The buffers to free, `[pointer, length]`. */
    #owned = [];
    /**
     * @param {{memory: WebAssembly.Memory, allocate: (length: number) => number,
     *   deallocate: (pointer: number, length: number) => void}} exports the exports of the module
     * @param {string} name the name of the module, e.g. `compiler.wasm`
     */
    constructor(exports, name) {
      this.#exports = exports;
      this.#name = name;
    }
    /** The bytes of the memory of the module, read again for every view: the memory grows. */
    #memory() {
      return this.#exports.memory.buffer;
    }
    /**
     * A new buffer of `length` bytes, freed with the others; 0 for a length of 0.
     *
     * @param {number} length the length in bytes
     * @returns {number} the address of the buffer
     * @throws {Error} when the module cannot allocate the buffer
     */
    allocate(length) {
      if (length === 0) return 0;
      const pointer = this.#exports.allocate(length) >>> 0;
      if (pointer === 0) {
        throw new Error(`${this.#name} could not allocate ${length} bytes`);
      }
      this.#owned.push([pointer, length]);
      return pointer;
    }
    /**
     * Copies bytes into a new buffer, freed with the others.
     *
     * @param {ArrayBufferView|ArrayBuffer} bytes the bytes: of a typed array its bytes, not its
     *   elements (a `Float64Array` of 2 values is 16 bytes)
     * @returns {[number, number]} the address and the length of the buffer, `[0, 0]` for no bytes
     */
    put(bytes) {
      const source = ArrayBuffer.isView(bytes) ? new Uint8Array(bytes.buffer, bytes.byteOffset, bytes.byteLength) : new Uint8Array(bytes);
      const pointer = this.allocate(source.length);
      if (source.length > 0) new Uint8Array(this.#memory(), pointer, source.length).set(source);
      return [pointer, source.length];
    }
    /**
     * Takes a buffer the module gave to the caller, so it is freed with the others; the null
     * pointer and a length of 0 are no buffer.
     *
     * @param {number} pointer the address of the buffer
     * @param {number} length its length in bytes
     */
    adopt(pointer, length) {
      if (pointer !== 0 && length !== 0) this.#owned.push([pointer >>> 0, length]);
    }
    /**
     * The buffers of a result, which a call wrote as pairs of words (the address and the length of
     * each) to `out`: the buffers are freed with the others, their bytes are copied.
     *
     * @param {number} out the address of the words, a buffer of `allocate` of `2 * pairs` words
     * @param {number} pairs the number of the buffers
     * @returns {Uint8Array[]} the bytes of each buffer, empty for a buffer the call left empty
     */
    results(out, pairs) {
      const words = this.words(out, 2 * pairs);
      const buffers = [];
      for (let k = 0; k < words.length; k += 2) buffers.push([words[k], words[k + 1]]);
      for (const [pointer, length] of buffers) this.adopt(pointer, length);
      return buffers.map(
        ([pointer, length]) => pointer === 0 || length === 0 ? new Uint8Array(0) : new Uint8Array(this.#memory(), pointer, length).slice()
      );
    }
    /**
     * The words of `wasm32` at an address, little-endian at any alignment.
     *
     * @param {number} pointer the address of the first word
     * @param {number} count the number of the words
     * @returns {number[]} the words, unsigned
     */
    words(pointer, count) {
      const view = new DataView(this.#memory(), pointer, WORD * count);
      return Array.from({ length: count }, (_, k) => view.getUint32(WORD * k, true));
    }
    /**
     * Frees every buffer, the last first; a buffer is freed once, whatever a free throws.
     *
     * @returns {unknown} the first error a free threw, `undefined` when none did
     */
    free() {
      let failure;
      for (const [pointer, length] of this.#owned.splice(0).reverse()) {
        try {
          this.#exports.deallocate(pointer, length);
        } catch (error) {
          failure ??= error;
        }
      }
      return failure;
    }
  };
  function withBuffers(exports, name, body) {
    const buffers = new Buffers(exports, name);
    let result;
    try {
      result = body(buffers);
    } catch (error) {
      buffers.free();
      throw error;
    }
    const failure = buffers.free();
    if (failure !== void 0) throw failure;
    return result;
  }
  var COMPILER_EXPORTS = ["allocate", "compile", "compile_kernel", "deallocate", "memory"];
  var JACOBIAN = {
    auto: "auto",
    "difference-quotient": "difference_quotient",
    analytic: "analytic"
  };
  function drivenIds(driven) {
    if (!Array.isArray(driven) || driven.some((id) => typeof id !== "string")) {
      throw new TypeError("driven must be an array of the SBML ids of species");
    }
    return driven;
  }
  var CompileError = class extends Error {
    constructor(message) {
      super(message);
      this.name = "CompileError";
    }
  };
  async function moduleOf(source) {
    const module = source instanceof WebAssembly.Module ? source : await WebAssembly.compile(source);
    const exports = new Set(WebAssembly.Module.exports(module).map((entry) => entry.name));
    const missing = COMPILER_EXPORTS.filter((name) => !exports.has(name));
    if (missing.length > 0) {
      throw new Error(`compiler.wasm does not export ${missing.join(", ")}`);
    }
    if (WebAssembly.Module.imports(module).length > 0) {
      throw new Error("compiler.wasm imports from its host, which this host does not provide");
    }
    return module;
  }
  var Compiler = class {
    /**
     * @param {WebAssembly.Module} module the compiled `compiler.wasm`
     * @param {WebAssembly.Instance} instance its instance
     */
    constructor(module, instance) {
      this.module = module;
      this.exports = instance.exports;
    }
    /**
     * Compiles an SBML Level 3 Version 2 document.
     *
     * @param {string} sbml the text of the document
     * @param {{optimize?: boolean, jacobian?: "auto"|"difference-quotient"|"analytic",
     *   parameterJacobian?: boolean, driven?: string[]}} options
     *   `optimize` runs the optimizer of the compiler (the default, the results are the same
     *   without it), `jacobian` is the source of the state Jacobian,
     *   `parameterJacobian: false` omits analytic parameter derivatives and their constants, and
     *   `driven` are the ids of the species to drive (each follows the path
     *   `X__value + X__slope * (time - driven__t_ref)` of three parameters, with the accumulator
     *   state `X__exchange`; `description.driven` lists them)
     * @returns {{wasm: Uint8Array, description: object}} `model.wasm` and `model.json`
     * @throws {CompileError} for a document the compiler refuses
     */
    compile(sbml, { optimize = true, jacobian = "auto", parameterJacobian = true, driven = [] } = {}) {
      if (typeof sbml !== "string") {
        throw new TypeError("the document of a compilation is text");
      }
      const choice = JACOBIAN[jacobian];
      if (choice === void 0) {
        throw new TypeError(`the Jacobian ${jacobian} is none of ${Object.keys(JACOBIAN)}`);
      }
      if (typeof optimize !== "boolean") {
        throw new TypeError("optimize must be a boolean");
      }
      if (typeof parameterJacobian !== "boolean") {
        throw new TypeError("parameterJacobian must be a boolean");
      }
      const options = {
        optimize,
        jacobian: choice,
        parameter_jacobian: parameterJacobian,
        driven: drivenIds(driven)
      };
      return this.run(sbml, options, this.exports.compile);
    }
    /**
     * Compiles an SBML Level 3 Version 2 document into a batched kernel (`kernel/2`): the model
     * with its RODAS4 integrator in one module, which `kernel.mjs` instantiates and which advances
     * many points (the cells of a tissue) per call. The bytes and the description are those of
     * `sbmlsim-core compile --kernel` (with `--driven`).
     *
     * @param {string} sbml the text of the document
     * @param {{driven?: string[]}} options `driven` are the ids of the species to drive, whose
     *   paths the caller writes into the parameters of every point before an advance
     *   (`description.model.driven` and `description.model.t_ref` give their indices)
     * @returns {{wasm: Uint8Array, description: object}} `kernel.wasm` and `kernel.json`
     * @throws {CompileError} for a document the compiler refuses, e.g. a model with events
     */
    compileKernel(sbml, { driven = [] } = {}) {
      if (typeof sbml !== "string") {
        throw new TypeError("the document of a compilation is text");
      }
      return this.run(sbml, { driven: drivenIds(driven) }, this.exports.compile_kernel);
    }
    /**
     * Runs a compilation of the module: the document and the JSON of the options into buffers,
     * `call(input, length, options, optionsLength, words)` of a function which writes its result
     * to four words (the description or the message, and the module), the result out of the
     * memory and every buffer freed.
     *
     * @param {string} sbml the text of the document
     * @param {object} options the options of the compilation, as the interface reads their JSON
     * @param {(input: number, length: number, options: number, optionsLength: number,
     *   words: number) => number} call the compilation, 1 for a document it compiled
     * @returns {{wasm: Uint8Array, description: object}} the module and the description
     * @throws {CompileError} for a document the compiler refuses
     */
    run(sbml, options, call) {
      const encoder2 = new TextEncoder();
      const document_ = encoder2.encode(sbml);
      const config = encoder2.encode(JSON.stringify(options));
      return withBuffers(this.exports, "compiler.wasm", (buffers) => {
        const input = buffers.put(document_);
        const settings = buffers.put(config);
        const words = buffers.allocate(4 * 4);
        const status = call(...input, ...settings, words);
        const [text2, wasm] = buffers.results(words, 2);
        if (status !== 1) {
          throw new CompileError(
            new TextDecoder().decode(text2) || "the compiler refused the document"
          );
        }
        return { wasm, description: JSON.parse(new TextDecoder().decode(text2)) };
      });
    }
    /**
     * Generate standalone ODE code or a document, without a server or simulation runtime.
     * @param {string|BufferSource} sbml source text or bytes
     * @param {"python"|"diffrax"|"julia"|"r"|"markdown"|"latex"|"typst"} format
     * @param {{simulator?:boolean,standalone?:boolean,symbols?:"id"|"name",source?:string,
     * documents?:Record<string,string>,location?:string,maxExpandedElements?:number}} options
     * @returns {{filename:string,content:string}}
     */
    exportOde(sbml, format, {
      simulator = true,
      standalone = true,
      symbols = "id",
      source,
      documents = {},
      location = "./model.xml",
      maxExpandedElements = 1e4
    } = {}) {
      if (typeof this.exports.export_ode !== "function") {
        throw new Error("compiler.wasm does not support ODE exports");
      }
      if (typeof simulator !== "boolean" || typeof standalone !== "boolean") {
        throw new TypeError("simulator and standalone must be booleans");
      }
      if (!Number.isSafeInteger(maxExpandedElements) || maxExpandedElements < 0) {
        throw new TypeError("maxExpandedElements must be a non-negative integer");
      }
      if (typeof sbml !== "string" && !ArrayBuffer.isView(sbml) && !(sbml instanceof ArrayBuffer)) {
        throw new TypeError("SBML source must be text or a BufferSource");
      }
      if (typeof format !== "string" || typeof location !== "string" || source !== void 0 && typeof source !== "string") {
        throw new TypeError("format, location and source must be strings");
      }
      if (!documents || typeof documents !== "object" || Array.isArray(documents) || Object.values(documents).some((value) => typeof value !== "string")) {
        throw new TypeError("documents must map source locations to XML strings");
      }
      const encoder2 = new TextEncoder();
      const bytes = typeof sbml === "string" ? encoder2.encode(sbml) : ArrayBuffer.isView(sbml) ? new Uint8Array(sbml.buffer, sbml.byteOffset, sbml.byteLength) : new Uint8Array(sbml);
      const config = encoder2.encode(JSON.stringify({
        format,
        location,
        documents,
        max_expanded_elements: maxExpandedElements,
        render: { simulator, standalone, symbols, source }
      }));
      if (bytes.byteLength > 100 * 1024 * 1024 || config.byteLength > 100 * 1024 * 1024) {
        throw new RangeError("The source or options exceed 100 MB");
      }
      const { export_ode } = this.exports;
      return withBuffers(this.exports, "compiler.wasm", (buffers) => {
        const input = buffers.put(bytes);
        const options = buffers.put(config);
        const words = buffers.allocate(4 * 4);
        const status = export_ode(...input, ...options, words);
        const [answer] = buffers.results(words, 2);
        const text2 = new TextDecoder().decode(answer);
        if (status !== 1) throw new CompileError(text2 || "The source export failed");
        return JSON.parse(text2);
      });
    }
  };
  async function createCompiler({ compiler }) {
    if (!compiler) {
      throw new TypeError("createCompiler needs compiler.wasm");
    }
    const module = await moduleOf(compiler);
    const instance = await WebAssembly.instantiate(module, {});
    return new Compiler(module, instance);
  }

  // calls.mjs
  var LITTLE_ENDIAN = new Uint8Array(new Float64Array([1]).buffer)[7] === 63;
  var I64 = [-(2n ** 63n), 2n ** 63n - 1n];
  var U64_MAX = 2n ** 64n - 1n;
  function snake(name) {
    return name.replace(/[A-Z]/g, (letter) => `_${letter.toLowerCase()}`);
  }
  function camel(name) {
    return name.replace(/_([a-z0-9])/g, (_, letter) => letter.toUpperCase());
  }
  var Request = class {
    /**
     * @param {string} name the function, for a message
     * @param {object} [options]
     * @param {boolean} [options.bigints] whether an array may hold `BigInt`s, converted to doubles
     *   (the statistics refuse them, as they did before 0.46.0)
     */
    constructor(name, { bigints = true } = {}) {
      this.name = name;
      this.bigints = bigints;
      this.chunks = [];
      this.length = 0;
    }
    /** The values as `{at, shape}` of the request, in the order numpy ravels them. */
    doubles(value, what) {
      const shape = [];
      const flat = [];
      const ragged = () => new TypeError(`${this.name}(): the nested arrays of ${what} are not of one shape`);
      const walk = (item, depth) => {
        if (typeof item === "number" || typeof item === "boolean") {
          if (depth !== shape.length) throw ragged();
          flat.push(Number(item));
          return;
        }
        const isView = ArrayBuffer.isView(item) && !(item instanceof DataView);
        if (!isView && !Array.isArray(item)) {
          throw new TypeError(`${this.name}(): ${what} is neither a number nor an array of numbers`);
        }
        if (depth === shape.length) {
          if (flat.length > 0) throw ragged();
          shape.push(item.length);
        } else if (depth > shape.length || shape[depth] !== item.length) {
          throw ragged();
        }
        if (isView && typeof item[0] !== "bigint") {
          if (depth !== shape.length - 1) throw ragged();
          for (let k = 0; k < item.length; k += 1) flat.push(item[k]);
          return;
        }
        for (const element of item) {
          walk(this.bigints && typeof element === "bigint" ? Number(element) : element, depth + 1);
        }
      };
      walk(value, 0);
      return this.push(Float64Array.from(flat), shape);
    }
    /** A vector of numbers alone, as `{at, shape}`; `what` is the whole subject of a message. */
    vector(values, what) {
      const isView = ArrayBuffer.isView(values) && !(values instanceof DataView);
      if (!isView && !Array.isArray(values)) throw new TypeError(`${what} is an array of numbers`);
      const flat = Float64Array.from(values, (x) => {
        if (typeof x !== "number") throw new TypeError(`${what} is an array of numbers`);
        return x;
      });
      return this.push(flat, [flat.length]);
    }
    /** A double alone; a boolean is 1 or 0, as `float` of python converts it. */
    number(value, what) {
      if (typeof value !== "number" && typeof value !== "boolean") {
        throw new TypeError(`${this.name}(): ${what} is a number`);
      }
      return this.push(Float64Array.of(Number(value)), []);
    }
    /** Adds values of a shape: their `{at, shape}`. */
    push(values, shape) {
      const at = this.length;
      this.chunks.push(values);
      this.length += values.length;
      return { at, shape };
    }
    /** An integer as its digits, of `i64` (`u64` of a seed). */
    integer(value, what, max = I64[1]) {
      let big;
      if (typeof value === "bigint") {
        big = value;
      } else if (Number.isSafeInteger(value)) {
        big = BigInt(value);
      } else {
        throw new TypeError(`${this.name}(): ${what} is an integer`);
      }
      if (big < I64[0] || big > max) {
        throw new RangeError(`${this.name}(): ${what} ${big} is past the integers it takes`);
      }
      return big.toString();
    }
    /** The bytes of the values, the little-endian bytes of their doubles. */
    bytes() {
      const values = new Float64Array(this.length);
      let at = 0;
      for (const chunk of this.chunks) {
        values.set(chunk, at);
        at += chunk.length;
      }
      if (!LITTLE_ENDIAN) {
        const view = new DataView(values.buffer);
        for (let k = 0; k < values.length; k += 1) view.setFloat64(8 * k, values[k], true);
      }
      return new Uint8Array(values.buffer);
    }
  };
  var KINDS = Object.freeze({
    /** numbers of any shape */
    array: (request, value, what) => request.doubles(value, what),
    number: (request, value, what) => request.number(value, what),
    integer: (request, value, what) => request.integer(value, what),
    seed: (request, value, what) => request.integer(value, what, U64_MAX),
    boolean: (request, value, what) => {
      if (typeof value !== "boolean") throw new TypeError(`${request.name}(): ${what} is a boolean`);
      return value;
    },
    text: (request, value, what) => {
      if (typeof value !== "string") throw new TypeError(`${request.name}(): ${what} is a string`);
      return value;
    },
    /** texts, each as `String` writes it (`str` of python) */
    strings: (request, value, what) => {
      if (value === null || typeof value === "string" || typeof value[Symbol.iterator] !== "function") {
        throw new TypeError(`${request.name}(): ${what} is an array of strings`);
      }
      return Array.from(value, String);
    }
  });
  function toJson(value) {
    if (typeof value === "bigint") return value.toString();
    if (typeof value === "number") {
      if (Number.isNaN(value)) return "nan";
      if (value === Infinity) return "inf";
      if (value === -Infinity) return "-inf";
      return value;
    }
    if (Array.isArray(value) || ArrayBuffer.isView(value)) return Array.from(value, toJson);
    if (value !== null && typeof value === "object") {
      return Object.fromEntries(Object.entries(value).map(([key, item]) => [key, toJson(item)]));
    }
    return value === void 0 ? null : value;
  }
  var NON_FINITE = Object.freeze({ inf: Infinity, "-inf": -Infinity, nan: NaN });
  function double(value) {
    return typeof value === "string" && Object.hasOwn(NON_FINITE, value) ? NON_FINITE[value] : value;
  }
  function drawSeed() {
    const [word] = globalThis.crypto.getRandomValues(new BigUint64Array(1));
    return Number(word >> 11n);
  }
  function seedDigits(seed, what) {
    if (seed === void 0 || seed === null) return void 0;
    const valid = typeof seed === "bigint" ? seed >= 0n && seed <= U64_MAX : Number.isSafeInteger(seed) && seed >= 0;
    if (!valid) {
      throw new RangeError(`${what} is an integer of [0, 2^64), a bigint past 2^53, not ${String(seed)}`);
    }
    return seed.toString();
  }
  var U64_MASK = (1n << 64n) - 1n;
  function mix64(value) {
    let z = value & U64_MASK;
    z = (z ^ z >> 30n) * 0xbf58476d1ce4e5b9n & U64_MASK;
    z = (z ^ z >> 27n) * 0x94d049bb133111ebn & U64_MASK;
    return z ^ z >> 31n;
  }
  function childSeed(seed, index) {
    const digits = seedDigits(seed, "the seed of a run");
    if (digits === void 0) throw new RangeError("the seed of a run is an integer of [0, 2^64), not none");
    const parent = BigInt(digits);
    const valid = typeof index === "bigint" ? index >= 0n : Number.isSafeInteger(index) && index >= 0;
    if (!valid) throw new RangeError(`the index of a simulation is a whole number, not ${String(index)}`);
    const at = BigInt(index);
    if (at === 0n) return parent;
    return mix64(parent + mix64(at * 0x9e3779b97f4a7c15n));
  }
  function withSeed(text2, digits) {
    if (digits === void 0) return text2;
    return text2 === "{}" ? `{"seed":${digits}}` : `${text2.slice(0, -1)},"seed":${digits}}`;
  }
  var BIG_SEED = /("seed"\s*:\s*)([0-9]{16,})(?=\s*[,}\]])/g;
  function u64Mark() {
    const bits = Array.from(
      globalThis.crypto.getRandomValues(new Uint32Array(2)),
      (word) => word.toString(16).padStart(8, "0")
    ).join("");
    return { text: `u64:${bits}:`, json: `\\u0001u64:${bits}:` };
  }
  function integerOf(digits) {
    const value = Number(digits);
    return Number.isSafeInteger(value) ? value : BigInt(digits);
  }
  function parseJson(text2) {
    BIG_SEED.lastIndex = 0;
    if (!BIG_SEED.test(text2)) return JSON.parse(text2);
    const mark = u64Mark();
    return JSON.parse(
      text2.replace(BIG_SEED, (_, field, digits) => `${field}"${mark.json}${digits}"`),
      (_key, value) => typeof value === "string" && value.startsWith(mark.text) ? integerOf(value.slice(mark.text.length)) : value
    );
  }
  function stringifyJson(value, replacer) {
    let mark;
    const text2 = JSON.stringify(value, function replace(key, item) {
      const replaced = replacer === void 0 ? item : replacer.call(this, key, item);
      if (typeof replaced !== "bigint") return replaced;
      mark ??= u64Mark();
      return `${mark.text}${replaced}`;
    });
    if (mark === void 0) return text2;
    return text2.replaceAll(new RegExp(`"\\${mark.json}(-?[0-9]+)"`, "g"), "$1");
  }
  function toDoubles(bytes) {
    if (LITTLE_ENDIAN) return new Float64Array(bytes.buffer, bytes.byteOffset, bytes.length / 8);
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.length);
    return Float64Array.from({ length: bytes.length / 8 }, (_, k) => view.getFloat64(8 * k, true));
  }
  function isDoubles(value) {
    return value !== null && typeof value === "object" && !Array.isArray(value) && Object.keys(value).length === 2 && typeof value.at === "number" && Array.isArray(value.shape);
  }
  function shaped(values, at, shape) {
    if (shape.length === 0) return values[at];
    if (shape.length === 1) return values.slice(at, at + shape[0]);
    const [rows, ...rest] = shape;
    const size = rest.reduce((product2, n) => product2 * n, 1);
    return Array.from({ length: rows }, (_, i) => shaped(values, at + i * size, rest));
  }
  function decode(value, values, key, item, name = "") {
    if (Array.isArray(value)) return value.map((element) => decode(element, values, key, item));
    if (isDoubles(value)) return shaped(values, value.at, value.shape);
    if (value !== null && typeof value === "object") {
      return Object.fromEntries(
        Object.entries(value).map(([k, element]) => [key(k), decode(element, values, key, item, k)])
      );
    }
    return item(name, value);
  }
  function createCall({ compiler, call, feature, ErrorClass, key = camel, item = (_, value) => value }) {
    const exports = compiler?.exports;
    const missing = ["allocate", "deallocate", "memory", call].filter((name) => exports?.[name] === void 0);
    if (missing.length > 0) {
      throw new Error(`compiler.wasm does not export ${missing.join(", ")}: it is built without the feature ${feature}`);
    }
    return (request, json2) => {
      const text2 = new TextEncoder().encode(JSON.stringify(json2));
      const bytes = request.bytes();
      const { status, answer, doubles: doubles2 } = withBuffers(exports, "compiler.wasm", (buffers) => {
        const input = buffers.put(text2);
        const values = buffers.put(bytes);
        const out = buffers.allocate(16);
        const status2 = exports[call](...input, ...values, out);
        const [answer2, doubles3] = buffers.results(out, 2);
        return { status: status2, answer: answer2, doubles: doubles3 };
      });
      const parsed = JSON.parse(new TextDecoder().decode(answer));
      if (status !== 1) {
        if (parsed.kind === "TypeError") throw new TypeError(parsed.message);
        throw new ErrorClass(parsed.kind, parsed.message);
      }
      return decode(parsed, toDoubles(doubles2), key, item);
    };
  }
  function isOptions(value) {
    return value !== null && typeof value === "object" && Object.getPrototypeOf(value) === Object.prototype;
  }
  function createCalls({ compiler, call, feature, ErrorClass, functions, kinds = {}, bigints = true }) {
    const run = createCall({ compiler, call, feature, ErrorClass });
    const all = { ...KINDS, ...kinds };
    const module = {};
    for (const [name, [positional, options = {}]] of Object.entries(functions)) {
      const parameters = positional.map((parameter) => parameter.split(":"));
      const jsName = camel(name);
      const fn = (...args) => {
        const request = new Request(jsName, { bigints });
        let given = {};
        if (args.length === parameters.length + 1 && (isOptions(args.at(-1)) || args.at(-1) === void 0)) {
          given = args.pop() ?? {};
        }
        if (args.length !== parameters.length) {
          throw new TypeError(
            `${jsName}() takes ${parameters.length} arguments and an object of options, not ${args.length} arguments`
          );
        }
        const json2 = { function: name };
        parameters.forEach(([parameter, kind], k) => {
          json2[parameter] = all[kind](request, args[k], parameter);
        });
        const unknown = Object.keys(given).filter((key) => !Object.hasOwn(options, key));
        if (unknown.length > 0) throw new TypeError(`${jsName}(): unknown options ${unknown.join(", ")}`);
        for (const [option, spec] of Object.entries(options)) {
          const required = spec.endsWith("!");
          const kind = required ? spec.slice(0, -1) : spec;
          const value = given[option];
          if (value === void 0 || value === null) {
            if (required) throw new TypeError(`${jsName}() needs the option ${option}`);
            continue;
          }
          json2[snake(option)] = all[kind](request, value, option);
        }
        return run(request, json2);
      };
      Object.defineProperty(fn, "name", { value: jsName });
      module[jsName] = fn;
    }
    const constants = run(new Request("constants"), { function: "constants" });
    return Object.assign(module, constants);
  }
  function bytesOf(arrays) {
    const n = arrays.reduce((sum, values) => sum + values.length, 0);
    const all = new Float64Array(n);
    let at = 0;
    for (const values of arrays) {
      all.set(values, at);
      at += values.length;
    }
    if (!LITTLE_ENDIAN) {
      const view = new DataView(all.buffer);
      for (let k = 0; k < n; k += 1) view.setFloat64(8 * k, all[k], true);
    }
    return new Uint8Array(all.buffer);
  }
  function encodeResults(simulated) {
    const tables = [];
    const results = simulated.map((result) => {
      if (result.error !== void 0) {
        return result.kind === void 0 ? { error: String(result.error) } : { error: String(result.error), kind: result.kind };
      }
      tables.push(result.values);
      if (result.sensitivities) {
        tables.push(result.sensitivities.values);
        return { columns: result.columns, n_rows: result.nRows, sensitivities: result.sensitivities.parameters };
      }
      return { columns: result.columns, n_rows: result.nRows };
    });
    return { results, bytes: bytesOf(tables) };
  }

  // stepper.mjs
  var STEPPER_EXPORTS = [
    "engine_stepper_new",
    "engine_stepper_advance",
    "engine_stepper_set_state",
    "engine_stepper_state",
    "engine_stepper_parameters",
    "engine_stepper_set_parameters",
    "engine_stepper_set_values",
    "engine_stepper_readout",
    "engine_stepper_values",
    "engine_stepper_copy",
    "engine_stepper_release"
  ];
  var TOKEN = /* @__PURE__ */ Symbol("stepper");
  function pairsOf(values, what) {
    let pairs;
    if (values instanceof Map) pairs = [...values];
    else if (values !== null && typeof values === "object" && typeof values[Symbol.iterator] === "function") {
      pairs = [...values];
    } else if (values !== null && typeof values === "object") pairs = Object.entries(values);
    else throw new TypeError(`${what} are neither an object nor pairs of id and value`);
    for (const pair of pairs) {
      if (!Array.isArray(pair) || pair.length !== 2 || typeof pair[0] !== "string") {
        throw new TypeError(`${what} are no pairs of an id and a value`);
      }
    }
    return pairs;
  }
  function doublesOf(values, what) {
    if (values instanceof Float64Array) return values;
    if (Array.isArray(values) || ArrayBuffer.isView(values)) return Float64Array.from(values, Number);
    throw new TypeError(`${what} is no array of numbers`);
  }
  function stateIdsOf(description) {
    return description.states.map(
      (state) => state.kind?.species?.stores_concentration ? `[${state.id}]` : state.id
    );
  }
  function createStepper(instance, { settings = {}, changes = {}, seed } = {}) {
    if (!STEPPER_EXPORTS.every((name) => typeof instance.exports[name] === "function")) {
      throw new UnsupportedError("this engine has no steppers");
    }
    if (settings === null || typeof settings !== "object" || Array.isArray(settings)) {
      throw new TypeError("the settings of a stepper are no object");
    }
    const pairs = pairsOf(changes, "the changes of a stepper");
    for (const [id, value] of pairs) {
      if (typeof value !== "number" || !Number.isFinite(value)) {
        throw new TypeError(`the change of ${id} is ${value}, no finite number`);
      }
    }
    const input = withSeed(JSON.stringify({ settings, changes: pairs }), seedDigits(seed, "the seed of a stepper"));
    const code = instance.call(instance.exports.engine_stepper_new, input);
    const { header, values } = instance.valuesOutput(code, "engine_stepper_new");
    const shared = {
      instance,
      stateIds: stateIdsOf(instance.description),
      parameterIds: instance.description.parameters.map((p) => p.id),
      parameterIndex: /* @__PURE__ */ new Map()
    };
    instance.description.parameters.forEach((p, at) => {
      if (!shared.parameterIndex.has(p.id)) shared.parameterIndex.set(p.id, at);
    });
    return new Stepper(TOKEN, shared, header, values);
  }
  var Stepper = class _Stepper {
    constructor(token, shared, { stepper, time }, state) {
      if (token !== TOKEN) throw new TypeError("use instance.stepper()");
      this._shared = shared;
      this._id = stepper;
      this._time = time;
      this._state = state;
      this._readout = null;
      this._closed = false;
    }
    /** The selection of every value of the state: `[S]` of a species which stores its concentration. */
    get stateIds() {
      return [...this._shared.stateIds];
    }
    /** The ids of the parameters of the model, in their order. */
    get parameterIds() {
      return [...this._shared.parameterIds];
    }
    /** The state, a new `Float64Array` in the order of `stateIds`. */
    get state() {
      this._check();
      return Float64Array.from(this._state);
    }
    /** The time of the state. */
    get time() {
      this._check();
      return this._time;
    }
    /** The parameters, a new `Float64Array` in the order of `parameterIds`. */
    get parameters() {
      const instance = this._instance();
      const code = instance.guard(() => instance.exports.engine_stepper_parameters(this._id));
      return instance.valuesOutput(code, "engine_stepper_parameters").values;
    }
    /**
     * Integrates from `state` at `t0` (the state and the time of the stepper without them) to `t1`
     * and gives `{ state, time, steps, rejected }`; the stepper holds that state afterwards.
     */
    advance(t1, { state, t0 } = {}) {
      const instance = this._instance();
      const y = state === void 0 || state === null ? this._state : doublesOf(state, "the state");
      const start = t0 === void 0 || t0 === null ? this._time : Number(t0);
      const ptr = instance.writeDoubles(y);
      const code = instance.guard(
        () => instance.exports.engine_stepper_advance(this._id, ptr, y.length, start, Number(t1))
      );
      const { header, values } = instance.valuesOutput(code, "engine_stepper_advance");
      this._state = values;
      this._time = header.time;
      return { state: Float64Array.from(values), time: header.time, steps: header.steps, rejected: header.rejected };
    }
    /** Sets the state and its time (the time of the stepper without one), without integrating. */
    setState(state, time) {
      const instance = this._instance();
      const y = Float64Array.from(doublesOf(state, "the state"));
      const t = time === void 0 || time === null ? this._time : Number(time);
      const ptr = instance.writeDoubles(y);
      const code = instance.guard(() => instance.exports.engine_stepper_set_state(this._id, ptr, y.length, t));
      instance.valuesOutput(code, "engine_stepper_set_state");
      this._state = y;
      this._time = t;
    }
    /** Sets parameters by their id (an object, a `Map` or pairs) for the advances after it. */
    setParameters(values) {
      const instance = this._instance();
      const pairs = pairsOf(values, "the parameters");
      const flat = new Float64Array(2 * pairs.length);
      pairs.forEach(([id, value], i) => {
        const at = this._shared.parameterIndex.get(id);
        if (at === void 0) {
          throw new EngineError("request", `model ${instance.description.id} has no parameter ${id}`);
        }
        flat[2 * i] = at;
        flat[2 * i + 1] = typeof value === "number" ? value : NaN;
      });
      const ptr = instance.writeDoubles(flat);
      const code = instance.guard(
        () => instance.exports.engine_stepper_set_parameters(this._id, ptr, pairs.length)
      );
      instance.valuesOutput(code, "engine_stepper_set_parameters");
    }
    /**
     * Sets values by selection (an object, a `Map` or pairs), one after the other in their order:
     * `S` the amount of a species, `[S]` its concentration (converted with the size of its
     * compartment at that point), any other id the value of its entity; a compartment keeps the
     * amounts of the species which store their amount (a species which stores its concentration
     * keeps it). Each value a finite number.
     */
    setValues(values) {
      const instance = this._instance();
      const pairs = pairsOf(values, "the values");
      for (const [id, value] of pairs) {
        if (typeof value !== "number" || !Number.isFinite(value)) {
          throw new TypeError(`the value of ${id} is ${value}, no finite number`);
        }
      }
      const code = instance.guard(() => {
        const bytes = instance.encoder.encode(JSON.stringify(pairs));
        const ptr = instance.inputBuffer(bytes.length);
        new Uint8Array(instance.memory.buffer, ptr, bytes.length).set(bytes);
        return instance.exports.engine_stepper_set_values(this._id, ptr, bytes.length);
      });
      const { header, values: state } = instance.valuesOutput(code, "engine_stepper_set_values");
      this._state = state;
      this._time = header.time;
    }
    /**
     * The values of the selections at the time and the state of the stepper, a `Float64Array` in
     * their order: the selections of a simulation, the rates of change `X'` and the elasticities
     * `uec(R, S)` (see `Readout` of the engine); the selections are resolved once and kept for the
     * reads of the same ones.
     */
    values(selections) {
      const instance = this._instance();
      if (!Array.isArray(selections) || !selections.every((id) => typeof id === "string")) {
        throw new TypeError("the selections are no array of ids");
      }
      const key = JSON.stringify(selections);
      if (this._readout !== key) {
        const code2 = instance.guard(() => {
          const bytes = instance.encoder.encode(key);
          const ptr = instance.inputBuffer(bytes.length);
          new Uint8Array(instance.memory.buffer, ptr, bytes.length).set(bytes);
          return instance.exports.engine_stepper_readout(this._id, ptr, bytes.length);
        });
        this._readout = null;
        instance.valuesOutput(code2, "engine_stepper_readout");
        this._readout = key;
      }
      const code = instance.guard(() => instance.exports.engine_stepper_values(this._id));
      return instance.valuesOutput(code, "engine_stepper_values").values;
    }
    /** A copy by its state in the same instance, which advances with the bits of this one. */
    copy() {
      const instance = this._instance();
      const code = instance.guard(() => instance.exports.engine_stepper_copy(this._id));
      const { header, values } = instance.valuesOutput(code, "engine_stepper_copy");
      return new _Stepper(TOKEN, this._shared, header, values);
    }
    /** Releases the stepper in its instance; a repeated close is harmless. */
    close() {
      if (this._closed) return;
      this._closed = true;
      const { instance } = this._shared;
      if (!instance.trapped) instance.guard(() => instance.exports.engine_stepper_release(this._id));
    }
    /** Throws for a closed stepper. */
    _check() {
      if (this._closed) throw new EngineError("request", "the stepper is closed");
    }
    /** The instance of an open stepper which did not trap. */
    _instance() {
      this._check();
      const { instance } = this._shared;
      if (instance.trapped) {
        throw new EngineError("internal", "the instance trapped before and is not used again");
      }
      return instance;
    }
  };

  // loader.mjs
  var MODEL_CONTRACT = "model/2";
  var MAX_MEMORY_PAGES = 65536;
  var ENGINE_SECTION = "sbmlsim.engine";
  var ENGINE_OUTPUT_FORMAT = 3;
  var WASI = "wasi_snapshot_preview1";
  var ENGINE_EXPORTS = [
    "engine_alloc",
    "engine_free",
    "engine_load",
    "engine_simulate",
    "engine_output_ptr",
    "engine_output_len",
    "engine_stats_ptr"
  ];
  var STATS_NAMES = [
    "steps",
    "rhs_evals",
    "jacobian_evals",
    "jacobian_rhs_evals",
    "jacobian_fallbacks",
    "linear_setups",
    "error_test_failures",
    "nonlinear_iterations",
    "nonlinear_convergence_failures",
    "root_evals",
    "integrations",
    "probe_rhs_evals",
    "steady_state_rhs_evals",
    "linear_iterations",
    "linear_convergence_failures",
    "jacobian_vector_evals",
    "preconditioner_evals",
    "preconditioner_solves",
    "sensitivity_rhs_evals",
    "sensitivity_model_rhs_evals",
    "sensitivity_jac_p_evals",
    "stability_order_reductions",
    "last_order",
    "current_order",
    "actual_initial_time_step",
    "last_time_step",
    "current_time_step",
    "current_time"
  ];
  var STATS_COUNTS = 24;
  var LITTLE_ENDIAN2 = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;
  var EngineError = class extends Error {
    constructor(kind, message, { flag, time } = {}) {
      super(`${kind}: ${message}`);
      this.name = "EngineError";
      this.kind = kind;
      this.detail = message;
      if (flag !== void 0) this.flag = flag;
      if (time !== void 0) this.time = time === null ? NaN : time;
    }
  };
  var UnsupportedError = class extends EngineError {
    constructor(message) {
      super("unsupported", message);
      this.name = "UnsupportedError";
    }
  };
  var WasiExit = class extends Error {
    constructor(code) {
      super(`engine.wasm called proc_exit(${code})`);
      this.name = "WasiExit";
      this.code = code;
    }
  };
  async function toModule(source, what) {
    if (source instanceof WebAssembly.Module) return source;
    try {
      return await WebAssembly.compile(source);
    } catch (error) {
      throw new Error(`${what} does not compile: ${error.message}`);
    }
  }
  function memoryMinimum(engineModule) {
    const sections = WebAssembly.Module.customSections(engineModule, ENGINE_SECTION);
    if (sections.length !== 1) {
      throw new Error(
        `engine.wasm has no custom section ${ENGINE_SECTION} with the minimum of its memory and the version of its output (the build script of sbmlsim-host adds it)`
      );
    }
    const { memory_minimum_pages: pages, output_format: format } = JSON.parse(
      new TextDecoder().decode(sections[0])
    );
    if (format === void 0) {
      throw new Error(
        `engine.wasm declares no output format in its section ${ENGINE_SECTION}, this loader reads ${ENGINE_OUTPUT_FORMAT}`
      );
    }
    if (format !== ENGINE_OUTPUT_FORMAT) {
      throw new Error(
        `engine.wasm writes the output format ${format}, this loader reads ${ENGINE_OUTPUT_FORMAT}`
      );
    }
    if (!Number.isInteger(pages) || pages < 0 || pages > MAX_MEMORY_PAGES) {
      throw new Error(`engine.wasm declares a memory of ${pages} pages`);
    }
    return pages;
  }
  function wasiImports(engineModule, getMemory, out) {
    let calls = 0;
    const decoders = /* @__PURE__ */ new Map();
    const lines = /* @__PURE__ */ new Map();
    const view = () => new DataView(getMemory().buffer);
    const write = (fd, bytes) => {
      if (!decoders.has(fd)) decoders.set(fd, new TextDecoder());
      let text2 = (lines.get(fd) ?? "") + decoders.get(fd).decode(bytes, { stream: true });
      let newline;
      while ((newline = text2.indexOf("\n")) >= 0) {
        (fd === 2 ? out.error : out.log)(text2.slice(0, newline));
        text2 = text2.slice(newline + 1);
      }
      lines.set(fd, text2);
    };
    const provided = {
      fd_write(fd, iovs, iovsLen, nwritten) {
        calls += 1;
        if (fd !== 1 && fd !== 2) return 8;
        const memory = view();
        let total = 0;
        for (let i = 0; i < iovsLen >>> 0; i += 1) {
          const ptr = memory.getUint32((iovs >>> 0) + 8 * i, true);
          const len = memory.getUint32((iovs >>> 0) + 8 * i + 4, true);
          write(fd, new Uint8Array(getMemory().buffer, ptr, len));
          total += len;
        }
        memory.setUint32(nwritten >>> 0, total, true);
        return 0;
      },
      proc_exit(code) {
        calls += 1;
        throw new WasiExit(code);
      },
      environ_get() {
        calls += 1;
        return 0;
      },
      environ_sizes_get(count, size) {
        calls += 1;
        const memory = view();
        memory.setUint32(count >>> 0, 0, true);
        memory.setUint32(size >>> 0, 0, true);
        return 0;
      },
      clock_time_get() {
        calls += 1;
        throw new Error("engine.wasm called WASI clock_time_get: the engine reads no clock");
      },
      random_get() {
        calls += 1;
        throw new Error("engine.wasm called WASI random_get: the engine draws no random bytes");
      }
    };
    const imports = {};
    for (const { module, name, kind } of WebAssembly.Module.imports(engineModule)) {
      if (module !== WASI || kind !== "function") continue;
      imports[name] = provided[name] ?? (() => {
        calls += 1;
        throw new Error(`engine.wasm called WASI ${name}, which the loader does not provide`);
      });
    }
    return { imports, calls: () => calls };
  }
  function checkRuntime(engineModule, mathlibModule) {
    let memory = false;
    for (const { module, name, kind } of WebAssembly.Module.imports(engineModule)) {
      if (module === "env" && name === "memory" && kind === "memory") memory = true;
      else if ((module === "model" || module === WASI) && kind === "function") continue;
      else throw new Error(`engine.wasm imports ${module}.${name}`);
    }
    if (!memory) throw new Error("engine.wasm imports no memory");
    const exports = new Set(WebAssembly.Module.exports(engineModule).map((e) => e.name));
    for (const name of ENGINE_EXPORTS) {
      if (!exports.has(name)) throw new Error(`engine.wasm does not export ${name}`);
    }
    const [mathImport] = WebAssembly.Module.imports(mathlibModule);
    if (mathImport) {
      throw new Error(
        `mathlib.wasm imports ${mathImport.module}.${mathImport.name}, it imports nothing`
      );
    }
  }
  function validateModelBytes(source) {
    const bytes = source instanceof ArrayBuffer ? new Uint8Array(source) : ArrayBuffer.isView(source) ? new Uint8Array(source.buffer, source.byteOffset, source.byteLength) : null;
    if (!bytes || bytes.length < 8) throw new Error("model.wasm is not a WASM binary");
    let pos = 8;
    const leb = (end) => {
      let value = 0;
      for (let shift = 0; shift < 35 && pos < end; shift += 7) {
        const byte = bytes[pos++];
        value += (byte & 127) * 2 ** shift;
        if (!(byte & 128)) return value;
      }
      throw new Error("invalid model.wasm section encoding");
    };
    while (pos < bytes.length) {
      const id = bytes[pos++];
      const length = leb(bytes.length);
      const end = pos + length;
      if (end > bytes.length) throw new Error("invalid model.wasm section length");
      if (id === 1) {
        const count = leb(end);
        for (let i = 0; i < count; i++) {
          if (bytes[pos++] !== 96) throw new Error("model.wasm has an unsupported type");
          for (let vector = 0; vector < 2; vector++) {
            const n = leb(end);
            for (let j = 0; j < n; j++) {
              if (pos >= end || ![127, 126, 125, 124, 123].includes(bytes[pos++])) {
                throw new Error("model.wasm has an unsupported reference type");
              }
            }
          }
        }
      }
      if (id === 13) throw new Error("model.wasm must not define exception tags");
      if ([4, 5, 8, 9, 11, 12].includes(id)) {
        if (id === 8 || id === 12 || leb(end) !== 0) {
          throw new Error("model.wasm must not define tables, memories, a start function, elements or data");
        }
      }
      if (id === 6) {
        const count = leb(end);
        for (let i = 0; i < count; i++) {
          const type = bytes[pos++];
          if (![127, 126, 125, 124].includes(type)) throw new Error("model.wasm has an unsupported global type");
          if (bytes[pos++] !== 0) throw new Error("model.wasm must not define mutable globals");
          const op = bytes[pos++];
          if (op === 65 || op === 66) {
            let n = 0;
            while (pos < end && n++ < 10 && bytes[pos++] & 128) {
            }
          } else if (op === 67) pos += 4;
          else if (op === 68) pos += 8;
          else throw new Error("model.wasm has an unsupported global initializer");
          if (pos >= end || bytes[pos++] !== 11) throw new Error("model.wasm has an invalid global initializer");
        }
      }
      pos = end;
    }
  }
  function withModelStubs(exports, desc) {
    if (typeof exports.model_jac_p !== "function") {
      if (desc.jacobian_p != null) throw new Error("model.wasm lacks the model_jac_p of its description");
      exports = { ...exports, model_jac_p() {
        throw new Error("model.wasm has no parameter Jacobian");
      } };
    }
    if (typeof exports.model_propensity !== "function") {
      if (desc.stochastic?.propensity) throw new Error("model.wasm lacks the model_propensity of its description");
      exports = { ...exports, model_propensity() {
        throw new Error("model.wasm has no kinetic law of a reaction");
      } };
    }
    const names = ["model_lu_fingerprint", "model_lu_refactor", "model_lu_solve"];
    const present = names.filter((name) => typeof exports[name] === "function").length;
    if (present === names.length) return exports;
    if (present !== 0) {
      throw new Error("model.wasm exports some of the functions of the kernel of the sparse LU, not all");
    }
    const missing = () => {
      throw new Error("model.wasm has no kernel of the sparse LU");
    };
    return { ...exports, model_lu_fingerprint: () => 0n, model_lu_refactor: missing, model_lu_solve: missing };
  }
  function checkModel(modelModule, mathlibModule) {
    const math = new Set(
      WebAssembly.Module.exports(mathlibModule).filter((e) => e.kind === "function").map((e) => e.name)
    );
    let memory = false;
    for (const { module, name, kind } of WebAssembly.Module.imports(modelModule)) {
      if (module === "env" && name === "memory" && kind === "memory") memory = true;
      else if (module === "math" && kind === "function" && math.has(name)) continue;
      else {
        throw new Error(
          `model.wasm imports ${module}.${name}, which is neither env.memory nor a function of mathlib`
        );
      }
    }
    if (!memory) throw new Error("model.wasm does not import env.memory");
  }
  function jsonText(value) {
    return typeof value === "string" ? value : stringifyJson(value);
  }
  async function createRuntime({
    engine,
    mathlib,
    console: out = globalThis.console,
    maxMemoryPages = MAX_MEMORY_PAGES
  }) {
    const engineModule = await toModule(engine, "engine.wasm");
    const mathlibModule = await toModule(mathlib, "mathlib.wasm");
    checkRuntime(engineModule, mathlibModule);
    const minimum = memoryMinimum(engineModule);
    if (!Number.isSafeInteger(maxMemoryPages) || maxMemoryPages < minimum || maxMemoryPages > MAX_MEMORY_PAGES) {
      throw new Error(`maxMemoryPages must be between ${minimum} and ${MAX_MEMORY_PAGES}`);
    }
    return {
      /** The compiled modules, which a worker gets to create a runtime of its own. */
      modules: { engine: engineModule, mathlib: mathlibModule },
      /**
       * Instantiates a model (a `WebAssembly.Module` or the bytes of `model.wasm`) with its
       * description (the text of `model.json` or its object) and loads it into a new engine.
       * Asynchronous (a Promise of the instance): bytes compile with `WebAssembly.compile`, which
       * browsers require for modules above a few KB on the main thread.
       */
      async instantiate(modelWasm, description) {
        const descText = jsonText(description);
        const desc = typeof description === "string" ? JSON.parse(description) : description;
        if (desc.contract !== MODEL_CONTRACT) {
          throw new Error(`the description is of the contract ${desc.contract}, not ${MODEL_CONTRACT}`);
        }
        if (!(modelWasm instanceof WebAssembly.Module)) validateModelBytes(modelWasm);
        const modelModule = await toModule(modelWasm, "model.wasm");
        const history = WebAssembly.Module.customSections(modelModule, "sbmlsim.history");
        const nDelays = desc.n_delays ?? 0;
        if (history.length > 1 || history.length === 0 && nDelays !== 0) {
          throw new Error("model.wasm history sites differ from its description");
        }
        if (history.length === 1) {
          const info = new DataView(history[0]);
          if (info.byteLength !== 8 || info.getUint32(0, true) !== 1 || info.getUint32(4, true) !== nDelays) {
            throw new Error("model.wasm history metadata differs from its description");
          }
        }
        checkModel(modelModule, mathlibModule);
        const certificates = WebAssembly.Module.customSections(modelModule, "sbmlsim.roots");
        const certificate = certificates.length === 1 && certificates[0].byteLength === 5 ? new DataView(certificates[0]) : null;
        const certifiedAlgebraicCount = certificate?.getUint8(0) === 1 ? certificate.getUint32(1, true) : 0;
        const memory = new WebAssembly.Memory({ initial: minimum, maximum: maxMemoryPages });
        const wasi = wasiImports(engineModule, () => memory, out);
        const math = await WebAssembly.instantiate(mathlibModule, {});
        const model = await WebAssembly.instantiate(modelModule, {
          env: { memory },
          math: math.exports
        });
        let engineInstance;
        try {
          engineInstance = await WebAssembly.instantiate(engineModule, {
            env: { memory },
            model: withModelStubs(model.exports, desc),
            [WASI]: wasi.imports
          });
        } catch (error) {
          if (error instanceof WebAssembly.LinkError) {
            throw new Error(`engine.wasm does not instantiate with the model: ${error.message}`);
          }
          throw error;
        }
        const instance = new Instance(engineInstance.exports, memory, wasi.calls, certifiedAlgebraicCount);
        instance.description = desc;
        if (engineInstance.exports._initialize) {
          instance.guard(() => engineInstance.exports._initialize());
        }
        instance.initializeCalls = wasi.calls();
        instance.load(descText, desc.id);
        return instance;
      }
    };
  }
  var preparedStates = /* @__PURE__ */ new WeakMap();
  var PreparedSimulation = class {
    constructor(token, state) {
      if (token !== preparedStates) throw new TypeError("use instance.prepare()");
      preparedStates.set(this, state);
    }
    get nValues() {
      return preparedStates.get(this).nValues;
    }
    close() {
      const state = preparedStates.get(this);
      if (state.closed) return;
      state.closed = true;
      state.instance.plans.delete(this);
      if (!state.instance.trapped) state.instance.guard(() => state.instance.exports.engine_release_prepared(state.handle));
    }
  };
  var Instance = class {
    #certifiedAlgebraicCount;
    constructor(exports, memory, calls, certifiedAlgebraicCount) {
      this.exports = exports;
      this.memory = memory;
      this.calls = calls;
      this.#certifiedAlgebraicCount = certifiedAlgebraicCount;
      this.trapped = false;
      this.encoder = new TextEncoder();
      this.decoder = new TextDecoder();
      this.inputPtr = 0;
      this.inputCapacity = 0;
      this.plans = /* @__PURE__ */ new Set();
      this.generation = 0;
    }
    /** The number of calls of the engine into WASI since the instance was created. */
    wasiCalls() {
      return this.calls();
    }
    /** The size of the memory of the instance in bytes. */
    memoryBytes() {
      return this.memory.buffer.byteLength;
    }
    /**
     * The statistics of the integrator of the last simulation: an object of the names of
     * `STATS_NAMES` to numbers (`engine_stats_ptr`), the counts and, after them, the times and
     * steps of the state of the solver.
     */
    stats() {
      if (this.trapped) {
        throw new EngineError("internal", "the instance trapped before and is not used again");
      }
      const ptr = this.guard(() => this.exports.engine_stats_ptr()) >>> 0;
      const view = new DataView(this.memory.buffer, ptr, 8 * STATS_NAMES.length);
      return Object.fromEntries(
        STATS_NAMES.map((name, i) => [
          name,
          i < STATS_COUNTS ? Number(view.getBigUint64(8 * i, true)) : view.getFloat64(8 * i, true)
        ])
      );
    }
    /** The address of the output of the last call in the memory (aligned to 8). */
    outputAddress() {
      return this.exports.engine_output_ptr() >>> 0;
    }
    /**
     * Simulates a request (an object of the contract `simulation/1` or its JSON text); gives
     * `{ columns, nRows, values }`, the values a `Float64Array` of the rows, row major, and
     * `rootGuard`, the state of the guard of the roots at the end, for a request which carried
     * `root_guard`. The result does not depend on the simulations before. An error of the engine
     * is an `EngineError`. Requests with sensitivity targets also return `sensitivities`,
     * whose `parameters` are the target ids and whose `values` are an owned Float64Array
     * in row, column, target order, even when the main table is borrowed.
     *
     * The values are a copy of the memory of the engine by default, which a caller owns and
     * keeps. `{ borrow: true }` hands out the view of that memory instead, without a copy, which
     * is the values of the result until the next call of the engine and then the values of
     * another result or, after the memory grew, of nothing: a borrowed table carries
     * `borrowed: true`, the `generation` it was read in, `valid()` and `copy()`, which refuses a
     * stale view, and a caller which keeps its values past the next call copies them. `{ into:
     * target }` reads them into a `Float64Array` of the caller, which reuses it across calls
     * (5x the speed of the copy of a result of 3 MiB, since it allocates nothing); a `target`
     * too small for the result is refused and a larger one is filled from the start, the table
     * holding its first `nRows * columns.length` values.
     */
    simulate(request, { borrow = false, into = null } = {}) {
      const code = this.call(this.exports.engine_simulate, jsonText(request));
      const output = this.output({ borrow, into });
      if (code === 0 && output.table) return output.table;
      if (code === 1 && output.error) throw output.error;
      throw new EngineError("internal", `engine_simulate returned ${code} with the output ${JSON.stringify(output.header)}`);
    }
    /**
     * A stepper of the model (since 0.49.0): an instance of its own in the memory of this one,
     * advanced from a given state one interval at a time, see `stepper.mjs`. `settings` are the
     * settings of the integrator of `simulation/1`, every field left out at its default, `changes`
     * the pre-initialization values of a request (an object, a `Map` or pairs of id and value).
     */
    stepper(options = {}) {
      if (this.trapped) throw new EngineError("internal", "the instance trapped before and is not used again");
      return createStepper(this, options);
    }
    /** Writes doubles into the input buffer of the engine and gives their address (aligned to 8). */
    writeDoubles(values) {
      const ptr = this.inputBuffer(values.length * 8);
      const view = new DataView(this.memory.buffer, ptr, values.length * 8);
      for (let i = 0; i < values.length; i += 1) view.setFloat64(i * 8, values[i], true);
      return ptr;
    }
    /**
     * The header and the values of the output of a call which answers a header with values behind
     * it (the calls of a stepper), the values a new `Float64Array`; throws the error of an output of
     * an error.
     */
    valuesOutput(code, name) {
      const { header, error, read } = this.readOutput();
      if (code !== 0) throw error ?? new EngineError("internal", `${name} returned ${code} without an error`);
      if (error) throw error;
      const n = read.available / 8;
      if (!Number.isInteger(n)) throw new EngineError("internal", `the output of ${name} holds no whole doubles`);
      return { header, values: read.doubles(n) };
    }
    /** Prepares fixed request structure once; varying IDs define the raw value order. */
    prepare(request, { varying = [] } = {}) {
      if (!["engine_prepare", "engine_simulate_prepared", "engine_release_prepared"].every((name) => typeof this.exports[name] === "function")) {
        throw new UnsupportedError("this engine does not support prepared requests");
      }
      if (this.trapped) throw new EngineError("internal", "the instance trapped before and is not used again");
      if (this.plans.size >= 32) throw new EngineError("request", "prepared request limit reached (32)");
      const code = this.call(this.exports.engine_prepare, jsonText({ request: typeof request === "string" ? parseJson(request) : request, varying }));
      const output = this.output();
      if (code !== 0) throw output.error ?? new EngineError("internal", "engine_prepare failed without an error");
      const { prepared: handle, n_values: nValues } = output.header;
      if (!Number.isInteger(handle) || !Number.isSafeInteger(nValues) || nValues < 0) throw new EngineError("internal", "invalid prepared request output");
      const plan = new PreparedSimulation(preparedStates, { instance: this, handle, nValues, closed: false });
      this.plans.add(plan);
      return plan;
    }
    /**
     * Runs a prepared request. `point` is the point of a batch: its draws of distrib, its order
     * of simultaneous events and the firings of a stochastic simulation come from the child
     * seed `point` of the seed of the request (the seed itself for the point 0), so the points
     * of a batch are independent replicates.
     */
    simulatePrepared(plan, values = [], point = 0) {
      const state = preparedStates.get(plan);
      if (!Number.isSafeInteger(point) || point < 0) throw new EngineError("request", `the point ${point} of a prepared request is no index`);
      if (point !== 0 && typeof this.exports.engine_simulate_prepared_at !== "function") {
        throw new UnsupportedError("this engine does not support the points of a prepared request");
      }
      if (!state || state.instance !== this || state.closed) throw new EngineError("request", "foreign or closed prepared request");
      if (this.trapped) throw new EngineError("internal", "the instance trapped before and is not used again");
      if (!Array.isArray(values) && !(values instanceof Float64Array) || values.length !== state.nValues || values.findIndex((value) => !Number.isFinite(value)) >= 0) {
        throw new EngineError("request", `prepared request requires ${state.nValues} finite values`);
      }
      const ptr = this.inputBuffer(values.length * 8);
      const view = new DataView(this.memory.buffer, ptr, values.length * 8);
      for (let i = 0; i < values.length; i++) view.setFloat64(i * 8, values[i], true);
      const code = this.guard(
        () => point === 0 ? this.exports.engine_simulate_prepared(state.handle, ptr, values.length) : this.exports.engine_simulate_prepared_at(state.handle, BigInt(point), ptr, values.length)
      );
      const output = this.output();
      if (code === 0 && output.table) return output.table;
      if (output.error) throw output.error;
      throw new EngineError("internal", "engine_simulate_prepared returned invalid output");
    }
    inputBuffer(length) {
      if (length > this.inputCapacity) {
        const capacity = Math.max(length, this.inputCapacity * 2, 256);
        const ptr = this.guard(() => this.exports.engine_alloc(capacity)) >>> 0;
        if (!ptr) throw new EngineError("internal", "engine_alloc found no memory for the input");
        if (this.inputCapacity) this.guard(() => this.exports.engine_free(this.inputPtr, this.inputCapacity));
        this.inputPtr = ptr;
        this.inputCapacity = capacity;
      }
      return this.inputPtr;
    }
    /** Loads the description (`engine_load`). */
    load(descText, id) {
      const before = this.calls();
      const code = this.call(this.exports.engine_load, descText);
      if (code !== 0) {
        const { error } = this.output();
        const message = error?.kind === "load" ? error.detail : `engine_load failed: ${error?.message}`;
        throw new Error(`the engine refuses the description of model ${id}: ${message}`);
      }
      if (this.#certifiedAlgebraicCount > 0 && typeof this.exports.engine_set_root_certificate === "function" && JSON.parse(descText).n_algebraic === this.#certifiedAlgebraicCount) {
        this.guard(() => this.exports.engine_set_root_certificate(1));
      }
      this.loadCalls = this.calls() - before;
    }
    /** Calls `engine_load` or `engine_simulate` with `text` in a buffer of the engine. */
    call(fn, text2) {
      if (this.trapped) {
        throw new EngineError("internal", "the instance trapped before and is not used again");
      }
      const bytes = this.encoder.encode(text2);
      const ptr = this.inputBuffer(bytes.length);
      new Uint8Array(this.memory.buffer, ptr, bytes.length).set(bytes);
      this.generation += 1;
      const code = this.guard(() => fn(ptr, bytes.length));
      return code;
    }
    /**
     * Runs a call of the engine; whatever it throws marks the instance and is an `EngineError`
     * `internal` ([`trapError`]), as a trap of the wasmtime host, but `WasiExit`.
     */
    guard(call) {
      try {
        return call();
      } catch (error) {
        this.trapped = true;
        if (error instanceof WasiExit) throw error;
        let panic = null;
        try {
          const { error: e } = this.output();
          if (e?.engineKind === "panic") panic = e.detail;
        } catch {
        }
        throw trapError(error, panic);
      }
    }
    /**
     * The output of the last call: `{ header, table }` or `{ header, error }`. `borrow` gives
     * the values as a view of the memory and `into` reads them into an array of the caller, see
     * `simulate`; the table then carries `borrowed`, the `generation` it was read in and
     * `valid()`, and a borrowed one `copy()`.
     */
    output({ borrow = false, into = null } = {}) {
      if (borrow && into) throw new EngineError("request", "a result is borrowed or read into an array of the caller, not both");
      const { header, error, read } = this.readOutput();
      if (error) return { header, error };
      if (header.prepared !== void 0) return { header };
      const { columns, n_rows: nRows } = header;
      const n = nRows * columns.length;
      const targets = header.sensitivities ?? [];
      const size = n * (1 + targets.length);
      if (!Array.isArray(targets) || !Number.isSafeInteger(size) || 8 * size !== read.available) {
        throw new EngineError(
          "internal",
          `the output of the engine does not hold ${nRows} rows of ${columns.length} columns`
        );
      }
      const values = borrow ? read.view(n) : into ? read.into(into, n) : read.doubles(n);
      const table = { columns, nRows, values };
      if (targets.length) {
        table.sensitivities = { parameters: targets, values: read.doubles(size - n, n) };
      }
      if (borrow) {
        const generation = this.generation;
        const instance = this;
        table.borrowed = true;
        table.generation = generation;
        table.valid = () => instance.generation === generation;
        table.copy = () => {
          if (instance.generation !== generation) {
            throw new EngineError("request", `the borrowed result of the generation ${generation} is stale, the engine is at ${instance.generation}; copy a result before the next call of the engine`);
          }
          return values.slice();
        };
      }
      if (header.root_guard !== void 0) table.rootGuard = header.root_guard;
      return { header, table };
    }
    /**
     * The output of the last call, read once for every caller (`output`, `valuesOutput`): its
     * header, the `EngineError` of a header of an error, and `read`, the bytes after the header
     * (`available`) and the first `n` values behind the header, which the output being aligned to
     * 8 makes a view of the memory, in three forms, all of them keeping the bits (NaN payloads
     * too): `doubles(n)` a new `Float64Array` of its own (the view copied once, since the next
     * call reuses the memory and growing it detaches every view of it), `into(target, n)` the
     * values read into an array of the caller, which it reuses across calls (5x the speed of
     * `doubles` for a result of 3 MiB, since it allocates nothing), and `view(n)` the view
     * itself, which no copy at all: it is the values of the engine until the next call of it,
     * see `simulate` and `Instance.generation`.
     */
    readOutput() {
      const ptr = this.exports.engine_output_ptr() >>> 0;
      const len = this.exports.engine_output_len() >>> 0;
      const buffer = this.memory.buffer;
      if (len < 4 || ptr + len > buffer.byteLength) {
        throw new EngineError("internal", "the output of the engine is outside of the memory");
      }
      const view = new DataView(buffer, ptr, len);
      const headerLength = view.getUint32(0, true);
      if (4 + headerLength > len) {
        throw new EngineError("internal", "the header of the output of the engine is cut off");
      }
      const header = JSON.parse(this.decoder.decode(new Uint8Array(buffer, ptr + 4, headerLength)));
      let error = null;
      if (header.error) {
        const { kind, message, flag, time } = header.error;
        const known = ["load", "request", "unsupported", "integration"];
        error = known.includes(kind) ? new EngineError(kind, message, { flag, time }) : new EngineError("internal", kind === "panic" ? `engine.wasm panicked: ${message}` : `an error of the unknown kind ${kind}: ${message}`);
        error.detail = message;
        error.engineKind = kind;
      }
      const start = Math.min(4 + headerLength + 7 & ~7, len);
      const read = {
        available: len - start,
        doubles(n, offset = 0) {
          if (LITTLE_ENDIAN2) return new Float64Array(buffer, ptr + start + 8 * offset, n).slice();
          const values = new Float64Array(n);
          for (let i = 0; i < n; i += 1) values[i] = view.getFloat64(start + 8 * (i + offset), true);
          return values;
        },
        view(n) {
          if (!LITTLE_ENDIAN2) {
            throw new EngineError("unsupported", "the memory of the engine is little endian, this host is not, so its values are read with a copy");
          }
          return new Float64Array(buffer, ptr + start, n);
        },
        into(target, n) {
          if (target.length < n) {
            throw new EngineError("request", `the array of ${target.length} values does not hold the ${n} values of the result`);
          }
          const values = target.length === n ? target : target.subarray(0, n);
          if (LITTLE_ENDIAN2) values.set(new Float64Array(buffer, ptr + start, n));
          else for (let i = 0; i < n; i += 1) values[i] = view.getFloat64(start + 8 * i, true);
          return values;
        }
      };
      return { header, error, read };
    }
  };
  function trapError(error, panic = null) {
    const what = error instanceof WebAssembly.RuntimeError ? "trapped" : `failed (${error?.name ?? "Error"})`;
    const message = `engine.wasm ${what}: ${error?.message ?? String(error)}${panic ? ` (${panic})` : ""}`;
    const mapped = new EngineError("internal", message);
    mapped.cause = error;
    return mapped;
  }

  // noise.mjs
  var NOISE_KINDS = ["additive", "proportional", "combined", "log"];
  var ROLES = { additive: ["a"], proportional: ["b"], combined: ["a", "b"], log: ["s"] };
  var INV_SQRT_2PI = 0.3989422804014327;
  async function createNoiseMath(mathlib) {
    const instance = mathlib instanceof WebAssembly.Module ? await WebAssembly.instantiate(mathlib, {}) : (await WebAssembly.instantiate(mathlib, {})).instance;
    const e = instance.exports;
    return { exp: e.math_exp, log: e.math_log, cdf: e.math_normal_cdf, ppf: e.math_normal_ppf };
  }
  function checkNoise(noise) {
    const roles = ROLES[noise?.kind];
    if (roles === void 0) {
      throw new Error(`The kind of an error model is one of ${JSON.stringify(NOISE_KINDS)}, not '${noise?.kind}'.`);
    }
    for (const role of roles) {
      const value = noise[role];
      if (!(typeof value === "number" && Number.isFinite(value) && value >= 0)) {
        throw new Error(`The parameter '${role}' of an error model is finite and not negative, not ${value}.`);
      }
    }
  }
  function hypot(x, y) {
    const ax = Math.abs(x);
    const ay = Math.abs(y);
    const large = ax >= ay ? ax : ay;
    const small = ax >= ay ? ay : ax;
    if (large === 0) return 0;
    const r = small / large;
    return large * Math.sqrt(1 + r * r);
  }
  function member(noise, f, math) {
    if (typeof f !== "number" || !Number.isFinite(f)) return null;
    switch (noise.kind) {
      case "additive":
        return [f, noise.a];
      case "proportional":
        return [f, noise.b * Math.abs(f)];
      case "combined":
        return [f, hypot(noise.a, noise.b * f)];
      default:
        return f > 0 ? [math.log(f), noise.s] : null;
    }
  }
  function mixtureAt(members, z, math) {
    let cdf = 0;
    let pdf = 0;
    for (const [location, scale] of members) {
      if (scale > 0) {
        const u = (z - location) / scale;
        cdf += math.cdf(u);
        pdf += math.exp(-0.5 * u * u) * INV_SQRT_2PI / scale;
      } else if (z >= location) {
        cdf += 1;
      }
    }
    const n = members.length;
    return [cdf / n, pdf / n];
  }
  function mixtureQuantile(members, q, math) {
    if (members.length === 0) return NaN;
    const zq = math.ppf(q);
    let lo = Infinity;
    let hi = -Infinity;
    for (const [location, scale] of members) {
      const quantile = location + scale * zq;
      if (quantile < lo) lo = quantile;
      if (quantile > hi) hi = quantile;
    }
    if (lo >= hi) return lo;
    const tolerance = 4 * Number.EPSILON * Math.max(Math.abs(lo), Math.abs(hi));
    let step = hi - lo;
    let z = lo + 0.5 * (hi - lo);
    for (let k = 0; k < 200; k += 1) {
      const [cdf, pdf] = mixtureAt(members, z, math);
      const g = cdf - q;
      if (g === 0) return z;
      if (g < 0) lo = z;
      else hi = z;
      if (hi - lo <= tolerance) return hi;
      const newton = z - g / pdf;
      let next = lo + 0.5 * (hi - lo);
      if (pdf > 0 && newton > lo && newton < hi && Math.abs(newton - z) <= 0.5 * step) {
        next = newton;
        if (Math.abs(newton - z) < tolerance) {
          const towards = g < 0 ? z + tolerance : z - tolerance;
          if (towards > lo && towards < hi) next = towards;
        }
      }
      step = Math.abs(next - z);
      z = next;
    }
    return hi;
  }
  function predictionBand(noise, rows, probabilities, math) {
    checkNoise(noise);
    for (const q of probabilities) {
      if (!(q > 0 && q < 1)) throw new Error(`The probability of a quantile of a prediction band is in (0, 1), not ${q}.`);
    }
    const times = rows.length === 0 ? 0 : rows[0].length;
    if (rows.some((row) => row.length !== times)) {
      throw new Error(`The rows of the draws of a prediction band have other lengths than ${times}.`);
    }
    const band = probabilities.map(() => new Array(times));
    const members = [];
    for (let t = 0; t < times; t += 1) {
      members.length = 0;
      for (const row of rows) {
        const one = member(noise, row[t], math);
        if (one !== null) members.push(one);
      }
      probabilities.forEach((q, k) => {
        const root = mixtureQuantile(members, q, math);
        const value = noise.kind === "log" ? math.exp(root) : root;
        band[k][t] = Number.isNaN(value) ? null : value;
      });
    }
    return band;
  }

  // pool.mjs
  var poolPlanStates = /* @__PURE__ */ new WeakMap();
  var preparedJob = /* @__PURE__ */ Symbol("prepared job");
  var PreparedPoolSimulation = class {
    constructor(token, state) {
      if (token !== poolPlanStates) throw new TypeError("use pool.prepare()");
      poolPlanStates.set(this, state);
    }
    get nValues() {
      return poolPlanStates.get(this).nValues;
    }
    close() {
      poolPlanStates.get(this).close();
    }
  };
  var DeadlineError = class extends Error {
    constructor(deadlineMs) {
      super(`worker deadline exceeded (${deadlineMs} ms)`);
      this.name = "TimeoutError";
      this.deadlineMs = deadlineMs;
    }
  };
  var WORKER_URL = new URL("./worker.mjs", "https://sbmlsim-core.invalid/");
  function defaultWorkers() {
    const cores = globalThis.navigator?.hardwareConcurrency ?? 2;
    return Math.max(1, Math.min(8, cores - 1));
  }
  var trampolines = /* @__PURE__ */ new Map();
  function browserWorker(url) {
    if (typeof globalThis.Worker !== "function") {
      throw new Error("this host has no Web Workers: give the pool a createWorker");
    }
    const script = new URL(url, globalThis.location?.href);
    const origin = globalThis.location?.origin;
    if (origin === void 0 || origin === "null" || script.origin === origin) {
      return new globalThis.Worker(script, { type: "module" });
    }
    let trampoline = trampolines.get(script.href);
    if (trampoline === void 0) {
      const source = `import ${JSON.stringify(script.href)};
`;
      trampoline = URL.createObjectURL(new Blob([source], { type: "text/javascript" }));
      trampolines.set(script.href, trampoline);
    }
    return new globalThis.Worker(trampoline, { type: "module" });
  }
  function listen(worker, onMessage, onError) {
    if (typeof worker.on === "function") {
      worker.on("message", onMessage);
      worker.on("error", onError);
      worker.on("messageerror", onError);
      worker.on("exit", (code) => onError(new Error(`the worker exited (${code})`)));
    } else {
      worker.addEventListener("message", (event) => onMessage(event.data));
      worker.addEventListener("error", (event) => {
        event.preventDefault?.();
        onError(event.error ?? new Error(event.message ?? "the worker failed"));
      });
      worker.addEventListener("messageerror", () => onError(new Error("a message of the worker could not be read")));
    }
  }
  function remoteError(fields) {
    if (fields.kind !== void 0 && ["EngineError", "UnsupportedError"].includes(fields.name)) {
      const error2 = new EngineError(fields.kind, fields.detail ?? fields.message, { flag: fields.flag, time: fields.time });
      if (fields.message) error2.message = fields.message;
      error2.name = fields.name;
      return error2;
    }
    const error = new Error(fields.message);
    if (fields.name) error.name = fields.name;
    return error;
  }
  var Slots = class {
    constructor(capacity) {
      this.capacity = capacity;
      this.taken = 0;
      this.waiting = [];
    }
    acquire(signal) {
      if (signal?.aborted) return Promise.reject(signal.reason);
      if (this.taken < this.capacity && this.waiting.length === 0) {
        this.taken += 1;
        return Promise.resolve(this.releaser());
      }
      return new Promise((resolve, reject) => {
        const waiter = { resolve, reject, signal, onAbort: null };
        if (signal) {
          waiter.onAbort = () => {
            const at = this.waiting.indexOf(waiter);
            if (at >= 0) this.waiting.splice(at, 1);
            reject(signal.reason);
          };
          signal.addEventListener("abort", waiter.onAbort, { once: true });
        }
        this.waiting.push(waiter);
      });
    }
    /** The function which gives one slot back, once. */
    releaser() {
      let released = false;
      return () => {
        if (released) return;
        released = true;
        this.taken -= 1;
        while (this.taken < this.capacity && this.waiting.length > 0) {
          const waiter = this.waiting.shift();
          if (waiter.signal) waiter.signal.removeEventListener("abort", waiter.onAbort);
          this.taken += 1;
          waiter.resolve(this.releaser());
        }
      };
    }
    /** Runs `task()` in a slot, which is given back when its promise settles. */
    async run(task, signal) {
      const release = await this.acquire(signal);
      try {
        return await task();
      } finally {
        release();
      }
    }
  };
  var poolSlots = /* @__PURE__ */ new WeakMap();
  function simulationSlots(pool, capacity) {
    const bound = Math.min(capacity, Number.isSafeInteger(pool.maxQueuedJobs) ? pool.maxQueuedJobs : capacity);
    let slots = poolSlots.get(pool);
    if (!slots) {
      slots = new Slots(bound);
      poolSlots.set(pool, slots);
    } else if (bound < slots.capacity) {
      slots.capacity = bound;
    }
    return slots;
  }
  async function createPool({
    engine,
    mathlib,
    workers = defaultWorkers(),
    createWorker = browserWorker,
    workerUrl = WORKER_URL,
    maxWorkers = 32,
    maxQueuedJobs = 1024,
    maxQueuedBytes = 64 * 2 ** 20,
    maxModelBytes = 128 * 2 ** 20,
    maxModels = 128,
    maxWorkerModels = 8,
    maxMemoryPages,
    maxTotalMemoryBytes = 2 ** 31,
    maxModuleBytes = 32 * 2 ** 20,
    maxDescriptionBytes = 16 * 2 ** 20,
    maxRequestBytes = 16 * 2 ** 20,
    deadlineMs = 3e4,
    hardAbort = false
  }) {
    if (!Number.isInteger(workers) || workers < 1) {
      throw new Error(`a pool needs at least one worker, not ${workers}`);
    }
    for (const [name, value] of Object.entries({ maxWorkers, maxQueuedJobs, maxQueuedBytes, maxModelBytes, maxModels, maxWorkerModels, maxTotalMemoryBytes, maxModuleBytes, maxDescriptionBytes, maxRequestBytes })) {
      if (!Number.isSafeInteger(value) || value < 1) throw new Error(`${name} must be a positive safe integer`);
    }
    if (workers > maxWorkers) throw new Error(`workers exceeds maxWorkers (${maxWorkers})`);
    const checkDeadline = (value) => {
      if (!Number.isFinite(value) || value < 0 || value > 2147483647) throw new Error("deadlineMs must be between 0 and 2147483647");
    };
    checkDeadline(deadlineMs);
    const checkModuleSize = (module) => {
      if (!(module instanceof WebAssembly.Module) && module?.byteLength > maxModuleBytes) {
        throw new Error(`module exceeds maxModuleBytes (${maxModuleBytes})`);
      }
    };
    checkModuleSize(engine);
    checkModuleSize(mathlib);
    const runtime = await createRuntime({ engine, mathlib, maxMemoryPages });
    const retained = workers * Math.min(maxWorkerModels, maxModels);
    const aggregatePages = Math.floor(maxTotalMemoryBytes / 65536 / retained);
    const sections = WebAssembly.Module.customSections(runtime.modules.engine, ENGINE_SECTION);
    const minimum = JSON.parse(new TextDecoder().decode(sections[0])).memory_minimum_pages;
    if (aggregatePages < minimum) {
      throw new Error(`maxTotalMemoryBytes (${maxTotalMemoryBytes}) cannot fit ${retained} retained instances at the engine minimum (${minimum} pages)`);
    }
    if (maxMemoryPages !== void 0 && maxMemoryPages > aggregatePages) {
      throw new Error(`maxMemoryPages (${maxMemoryPages}) exceeds maxTotalMemoryBytes (${maxTotalMemoryBytes}) for ${retained} retained instances; lower workers/maxWorkerModels or raise the total budget`);
    }
    maxMemoryPages ??= Math.min(MAX_MEMORY_PAGES, aggregatePages);
    const checkTextSize = (text2, maximum, name) => {
      if (typeof text2 !== "string") throw new Error(`${name} must serialize to JSON text`);
      let bytes = 0;
      for (let i = 0; i < text2.length; i++) {
        const code = text2.charCodeAt(i);
        if (code < 128) bytes += 1;
        else if (code < 2048) bytes += 2;
        else if (code >= 55296 && code <= 56319 && text2.charCodeAt(i + 1) >= 56320 && text2.charCodeAt(i + 1) <= 57343) {
          bytes += 4;
          i++;
        } else bytes += 3;
        if (bytes > maximum) throw new Error(`${name} exceeds its byte limit (${maximum})`);
      }
      return bytes;
    };
    const models = /* @__PURE__ */ new Map();
    const plans = /* @__PURE__ */ new Map();
    let nextPlanId = 1;
    const loadingModels = /* @__PURE__ */ new Set();
    const slots = [];
    const queue = /* @__PURE__ */ new Map();
    let queuedBytes = 0;
    let modelBytes = 0;
    const dequeue = (job) => {
      if (queue.delete(job.id)) queuedBytes -= job.bytes;
    };
    let pumping = false;
    let nextId = 1;
    let closed = false;
    const settle = (job, error, result, failed = true) => {
      if (job.settled) return;
      job.settled = true;
      job.signal?.removeEventListener("abort", job.onAbort);
      if (failed) job.reject(error);
      else job.resolve(result);
    };
    const stop = (worker) => {
      try {
        Promise.resolve(worker.terminate()).catch(() => {
        });
      } catch {
      }
    };
    const spawn = () => {
      const slot = { worker: createWorker(workerUrl), models: /* @__PURE__ */ new Set(), plans: /* @__PURE__ */ new Set(), job: null, dead: false };
      try {
        listen(
          slot.worker,
          (message) => {
            const job = slot.job;
            if (slot.dead || !job || message?.id !== job.id) return;
            clearTimeout(job.timer);
            slot.job = null;
            if (message.type === "prepared") {
              settle(job, null, message.nValues, false);
            } else if (message.type === "result") {
              const table = { columns: message.columns, nRows: message.nRows, values: message.values };
              if (message.sensitivities !== void 0) table.sensitivities = message.sensitivities;
              if (message.rootGuard !== void 0) table.rootGuard = message.rootGuard;
              settle(job, null, table, false);
            } else {
              settle(job, remoteError(message.error ?? {}));
            }
            pump();
          },
          (error) => retire(slot, error)
        );
        slot.worker.postMessage({ type: "init", ...runtime.modules, maxMemoryPages });
      } catch (error) {
        slot.dead = true;
        stop(slot.worker);
        throw error;
      }
      slots.push(slot);
      return slot;
    };
    const retire = (slot, error) => {
      if (slot.dead) return;
      slot.dead = true;
      const index = slots.indexOf(slot);
      if (index >= 0) slots.splice(index, 1);
      stop(slot.worker);
      if (slot.job) {
        clearTimeout(slot.job.timer);
        settle(slot.job, error);
      }
      slot.job = null;
      pump();
    };
    const pump = () => {
      if (pumping) return;
      pumping = true;
      try {
        while (!closed && queue.size > 0) {
          const job = queue.values().next().value;
          const key = job.key;
          const idle = slots.filter((slot2) => !slot2.job);
          let slot = idle.find((s) => s.models.has(key)) ?? idle[0];
          if (!slot && slots.length >= workers) return;
          dequeue(job);
          try {
            slot ??= spawn();
            slot.job = job;
            if (job.deadlineMs > 0) job.timer = setTimeout(() => retire(slot, new DeadlineError(job.deadlineMs)), job.deadlineMs);
            if (!slot.models.has(job.key)) {
              if (slot.models.size >= maxWorkerModels) {
                const oldest = slot.models.values().next().value;
                slot.worker.postMessage({ type: "removeModel", key: oldest });
                slot.models.delete(oldest);
                for (const id of slot.plans) if (plans.get(id)?.key === oldest) slot.plans.delete(id);
              }
              const { module, description } = models.get(job.key);
              slot.worker.postMessage({ type: "model", key: job.key, module, description });
            }
            slot.models.delete(job.key);
            slot.models.add(job.key);
            if (job.prepared) {
              const state = job.prepared;
              const definition = slot.plans.has(state.id) ? {} : { request: state.request, varying: state.varying };
              slot.worker.postMessage({ type: job.type, id: job.id, key: job.key, planId: state.id, values: job.values, point: job.point, ...definition }, job.values ? [job.values.buffer] : []);
              slot.plans.add(state.id);
            } else slot.worker.postMessage({ type: "simulate", id: job.id, key: job.key, request: job.request });
          } catch (error) {
            settle(job, error);
            if (slot) retire(slot, error);
          }
        }
      } finally {
        pumping = false;
      }
    };
    const api = {
      /** The most workers of the pool. */
      size: workers,
      /** Effective per-instance and aggregate linear-memory policies. */
      maxMemoryPages,
      maxTotalMemoryBytes,
      /** The most requests which wait in the queue; one more is refused. */
      maxQueuedJobs,
      /** The compiled modules of the runtime. */
      modules: runtime.modules,
      /**
       * Adds a model under a key: `model` is a `WebAssembly.Module` or the bytes of `model.wasm`
       * (compiled here once), `description` the text of `model.json` or its object. A Promise;
       * a key which exists already is refused.
       */
      async addModel(key, model, description) {
        if (closed) throw new Error("the pool is closed");
        if (models.has(key) || loadingModels.has(key)) throw new Error(`the pool has a model ${key} already`);
        if (models.size + loadingModels.size >= maxModels) throw new Error(`model limit reached (${maxModels})`);
        checkModuleSize(model);
        if (!(model instanceof WebAssembly.Module)) validateModelBytes(model);
        const text2 = typeof description === "string" ? description : JSON.stringify(description);
        const bytes = checkTextSize(text2, maxDescriptionBytes, "description") + (model instanceof WebAssembly.Module ? 0 : model.byteLength);
        if (modelBytes + bytes > maxModelBytes) throw new Error(`registered models exceed maxModelBytes (${maxModelBytes})`);
        loadingModels.add(key);
        modelBytes += bytes;
        let registered = false;
        try {
          const module = model instanceof WebAssembly.Module ? model : await WebAssembly.compile(model);
          if (closed) throw new Error("the pool is closed");
          models.set(key, { module, description: text2, bytes });
          registered = true;
        } finally {
          if (loadingModels.delete(key) && !registered) modelBytes -= bytes;
        }
      },
      /** Removes an idle model; queued/running users must complete or abort first. */
      removeModel(key) {
        if (loadingModels.has(key) || [...queue.values()].some((job) => job.key === key) || slots.some((slot) => slot.job?.key === key)) {
          throw new Error(`model ${key} is in use`);
        }
        const model = models.get(key);
        if (!model) return false;
        for (const state of [...plans.values()]) if (state.key === key) state.close();
        models.delete(key);
        modelBytes -= model.bytes;
        for (const slot of [...slots]) {
          if (!slot.models.delete(key)) continue;
          try {
            slot.worker.postMessage({ type: "removeModel", key });
          } catch (error) {
            retire(slot, error);
          }
        }
        return true;
      },
      /** Whether the pool has a model under a key. */
      hasModel(key) {
        return models.has(key);
      },
      async prepare(key, request, { varying = [] } = {}) {
        if (closed) throw new Error("the pool is closed");
        if (!models.has(key)) throw new Error(`the pool has no model ${key}`);
        if (plans.size >= 32) throw new Error("prepared request limit reached (32)");
        const text2 = typeof request === "string" ? request : stringifyJson(request);
        const bytes = checkTextSize(text2, maxRequestBytes, "request");
        const varyingText = JSON.stringify(varying);
        const varyingBytes = checkTextSize(varyingText, maxRequestBytes, "varying");
        if (modelBytes + bytes + varyingBytes > maxModelBytes) throw new Error(`prepared requests exceed maxModelBytes (${maxModelBytes})`);
        const state = { owner: api, id: nextPlanId++, key, request: text2, varying: JSON.parse(varyingText), bytes: bytes + varyingBytes, nValues: 0, closed: false };
        const plan = new PreparedPoolSimulation(poolPlanStates, state);
        state.close = () => {
          if (state.closed) return;
          state.closed = true;
          plans.delete(state.id);
          modelBytes -= state.bytes;
          const error = new Error("the prepared request is closed");
          for (const job of [...queue.values()]) if (job.prepared === state) {
            dequeue(job);
            settle(job, error);
          }
          for (const slot of [...slots]) if (slot.plans.delete(state.id)) {
            try {
              slot.worker.postMessage({ type: "releasePrepared", key, planId: state.id });
            } catch (error2) {
              retire(slot, error2);
            }
          }
        };
        plans.set(state.id, state);
        modelBytes += state.bytes;
        try {
          state.nValues = await api.simulate(key, { [preparedJob]: { type: "prepare", prepared: state } });
          if (state.closed || closed) throw new Error("the prepared request is closed");
          return plan;
        } catch (error) {
          state.close();
          throw error;
        }
      },
      /**
       * Runs the prepared request `plan` with the values of its varying targets in a worker;
       * resolves as `simulate`. `point` (default 0) is the point of a batch, as the argument of
       * `instance.simulatePrepared` of the loader: its draws of distrib, its order of
       * simultaneous events and the firings of a stochastic simulation come from the child seed
       * `point` of the seed of the request (the seed itself for the point 0), so the points are
       * independent replicates whose results do not depend on the worker which runs them. The
       * other options are the ones of `simulate`.
       */
      simulatePrepared(plan, values = [], { point = 0, ...options } = {}) {
        const state = poolPlanStates.get(plan);
        if (!state || state.owner !== api || state.closed) return Promise.reject(new Error("foreign or closed prepared request"));
        if (!Number.isSafeInteger(point) || point < 0) return Promise.reject(new Error(`the point ${point} of a prepared request is no index`));
        if (!Array.isArray(values) && !(values instanceof Float64Array) || values.length !== state.nValues || values.findIndex((value) => !Number.isFinite(value)) >= 0) {
          return Promise.reject(new Error(`prepared request requires ${state.nValues} finite values`));
        }
        return api.simulate(state.key, { [preparedJob]: { type: "simulatePrepared", prepared: state, values: Float64Array.from(values), point } }, options);
      },
      /**
       * Simulates a request of `simulation/1` (an object or its JSON text) on the model `key` in
       * a worker; resolves to `{ columns, nRows, values }` as `instance.simulate` of the loader,
       * the values a `Float64Array`. `signal` (an `AbortSignal`) drops the request, see the module
       * comment.
       */
      simulate(key, request, { signal, deadlineMs: jobDeadline = deadlineMs, hardAbort: jobHardAbort = hardAbort } = {}) {
        return new Promise((resolve, reject) => {
          if (closed) throw new Error("the pool is closed");
          if (!models.has(key)) throw new Error(`the pool has no model ${key}`);
          checkDeadline(jobDeadline);
          if (queue.size >= maxQueuedJobs) throw new Error(`pool queue limit reached (${maxQueuedJobs})`);
          signal?.throwIfAborted();
          const prepared = request?.[preparedJob];
          const text2 = prepared ? "" : typeof request === "string" ? request : stringifyJson(request, (_key, value) => {
            if (typeof value === "function" || typeof value === "symbol") {
              throw new DOMException("request values could not be cloned", "DataCloneError");
            }
            return value;
          });
          const bytes = prepared ? prepared.values?.byteLength ?? prepared.prepared.bytes : checkTextSize(text2, maxRequestBytes, "request");
          if (bytes > maxRequestBytes) throw new Error(`request exceeds its byte limit (${maxRequestBytes})`);
          if (queuedBytes + bytes > maxQueuedBytes) throw new Error(`pool queue exceeds maxQueuedBytes (${maxQueuedBytes})`);
          const job = { ...prepared, bytes, id: nextId++, key, request: text2, signal, resolve, reject, settled: false, deadlineMs: jobDeadline };
          job.onAbort = () => {
            dequeue(job);
            settle(job, signal.reason);
            const slot = slots.find((slot2) => slot2.job === job);
            if (slot && jobHardAbort) retire(slot, signal.reason);
          };
          signal?.addEventListener("abort", job.onAbort, { once: true });
          queue.set(job.id, job);
          queuedBytes += bytes;
          pump();
        });
      },
      /**
       * Terminates the workers; every queued and running request is rejected, and the pool takes
       * no more.
       */
      close() {
        if (closed) return;
        closed = true;
        for (const state of [...plans.values()]) state.close();
        const error = new Error("the pool is closed");
        for (const job of queue.values()) settle(job, error);
        queue.clear();
        queuedBytes = 0;
        models.clear();
        loadingModels.clear();
        modelBytes = 0;
        for (const slot of slots.splice(0)) {
          slot.dead = true;
          stop(slot.worker);
          if (slot.job) {
            clearTimeout(slot.job.timer);
            settle(slot.job, error);
          }
        }
      }
    };
    return api;
  }

  // panels.mjs
  var CORE_VERSION = "0.111.0";
  var ENGINE = `sbmlsim-core ${CORE_VERSION}`;
  var BUNDLE_CONTRACT = "panelbundle/8";
  var PANEL_CONTRACT = "panel/2";
  var POPULATION_CONTRACT = "populationpanel/1";
  var POPULATION_RESULT_CONTRACT = "populationresult/1";
  var MAX_POPULATION_SIMULATIONS = 4096;
  var MAX_RUN_BYTES = 64 * 1024 * 1024;
  var MAX_ID = 128;
  var MAX_KNOBS = 16;
  var MAX_DRAWS = 256;
  var MAX_GRID = 64;
  var DEFAULT_LIMITS = Object.freeze({ knobs: MAX_KNOBS, grid: MAX_GRID });
  var MAX_QUEUED_SIMULATIONS = 256;
  var REQUEST_FIELDS = /* @__PURE__ */ new Set(["values", "grid", "variant", "draws"]);
  var POPULATION_FIELDS = /* @__PURE__ */ new Set(["values", "scan", "variant"]);
  var HttpError = class extends Error {
    constructor(status, detail, headers = {}) {
      super(detail);
      this.status = status;
      this.headers = headers;
    }
  };
  function bodyJson(body) {
    try {
      return JSON.stringify(body);
    } catch (error) {
      if (error instanceof TypeError) return stringifyJson(body);
      throw error;
    }
  }
  function json(status, body, headers = {}) {
    return new Response(bodyJson(body), {
      status,
      headers: { "content-type": "application/json", ...headers }
    });
  }
  function pyList(ids) {
    return `[${ids.map((id) => `'${id}'`).join(", ")}]`;
  }
  function knobValues(knob, n = knob.steps) {
    if (knob.kind === "choice") return knob.choices.map((choice) => choice.value);
    if (!Number.isInteger(n) || n < 1) throw new Error(`a grid over the knob '${knob.id}' needs a point, not ${n}`);
    const low = knob.min;
    const high = knob.max;
    if (n === 1) return [low];
    const last = n - 1;
    const inner = [];
    for (let i = 1; i < last; i += 1) inner.push((low * (last - i) + high * i) / last);
    return [low, ...inner, high];
  }
  function canonicalJson(value) {
    if (typeof value === "bigint") return value.toString();
    if (value === null || typeof value !== "object") {
      return JSON.stringify(value ?? null).replace(
        /[\u0080-￿]/g,
        (c) => `\\u${c.charCodeAt(0).toString(16).padStart(4, "0")}`
      );
    }
    if (Array.isArray(value)) return `[${value.map((v) => canonicalJson(v)).join(",")}]`;
    const keys = Object.keys(value).filter((key) => value[key] !== void 0).sort();
    return `{${keys.map((key) => `${canonicalJson(key)}:${canonicalJson(value[key])}`).join(",")}}`;
  }
  var SHA256_K = new Uint32Array([
    1116352408,
    1899447441,
    3049323471,
    3921009573,
    961987163,
    1508970993,
    2453635748,
    2870763221,
    3624381080,
    310598401,
    607225278,
    1426881987,
    1925078388,
    2162078206,
    2614888103,
    3248222580,
    3835390401,
    4022224774,
    264347078,
    604807628,
    770255983,
    1249150122,
    1555081692,
    1996064986,
    2554220882,
    2821834349,
    2952996808,
    3210313671,
    3336571891,
    3584528711,
    113926993,
    338241895,
    666307205,
    773529912,
    1294757372,
    1396182291,
    1695183700,
    1986661051,
    2177026350,
    2456956037,
    2730485921,
    2820302411,
    3259730800,
    3345764771,
    3516065817,
    3600352804,
    4094571909,
    275423344,
    430227734,
    506948616,
    659060556,
    883997877,
    958139571,
    1322822218,
    1537002063,
    1747873779,
    1955562222,
    2024104815,
    2227730452,
    2361852424,
    2428436474,
    2756734187,
    3204031479,
    3329325298
  ]);
  function sha256Bytes(bytes) {
    const length = bytes.length;
    const padded = new Uint8Array(length + 9 + 63 >> 6 << 6);
    padded.set(bytes);
    padded[length] = 128;
    const view = new DataView(padded.buffer);
    view.setUint32(padded.length - 8, Math.floor(length / 536870912));
    view.setUint32(padded.length - 4, length << 3 >>> 0);
    const h = new Uint32Array([1779033703, 3144134277, 1013904242, 2773480762, 1359893119, 2600822924, 528734635, 1541459225]);
    const w = new Uint32Array(64);
    const rotr = (x, n) => x >>> n | x << 32 - n;
    for (let offset = 0; offset < padded.length; offset += 64) {
      for (let i = 0; i < 16; i += 1) w[i] = view.getUint32(offset + 4 * i);
      for (let i = 16; i < 64; i += 1) {
        const s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ w[i - 15] >>> 3;
        const s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ w[i - 2] >>> 10;
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
      }
      let [a, b, c, d, e, f, g, k] = h;
      for (let i = 0; i < 64; i += 1) {
        const t1 = k + (rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25)) + (e & f ^ ~e & g) + SHA256_K[i] + w[i];
        const t2 = (rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22)) + (a & b ^ a & c ^ b & c);
        k = g;
        g = f;
        f = e;
        e = d + t1 >>> 0;
        d = c;
        c = b;
        b = a;
        a = t1 + t2 >>> 0;
      }
      h[0] += a;
      h[1] += b;
      h[2] += c;
      h[3] += d;
      h[4] += e;
      h[5] += f;
      h[6] += g;
      h[7] += k;
    }
    const digest = new Uint8Array(32);
    const out = new DataView(digest.buffer);
    h.forEach((word, i) => out.setUint32(4 * i, word));
    return digest;
  }
  async function sha256Hex(text2) {
    const bytes = new TextEncoder().encode(text2);
    const digest = globalThis.crypto?.subtle ? new Uint8Array(await globalThis.crypto.subtle.digest("SHA-256", bytes)) : sha256Bytes(bytes);
    return Array.from(digest, (byte) => byte.toString(16).padStart(2, "0")).join("");
  }
  function route(path) {
    const parts = path.split("/").slice(1).map((part) => decodeURIComponent(part));
    if (parts.length < 4 || parts[0] !== "api" || parts[1] !== "models") return null;
    const model = parts[2];
    if (parts.length === 4 && parts[3] === "app") return { name: "app", method: "GET", model };
    const kinds = { maps: "map", figures: "figure", populations: "population" };
    if (Object.hasOwn(kinds, parts[3]) && (parts.length === 5 || parts.length === 6)) {
      const kind = kinds[parts[3]];
      if (parts.length === 5) return { name: kind, method: "GET", model, panel: parts[4] };
      if (parts[5] === "simulate") return { name: `${kind}Simulate`, method: "POST", model, panel: parts[4] };
      return null;
    }
    if (parts[3] !== "panels" || parts.length < 5) return null;
    const panel = parts[4];
    if (parts.length === 5) return { name: "panel", method: "GET", model, panel };
    if (parts.length === 6 && parts[5] === "data") return { name: "data", method: "GET", model, panel };
    if (parts.length === 6 && parts[5] === "simulate") return { name: "simulate", method: "POST", model, panel };
    return null;
  }
  async function readInput(input, init) {
    const request = typeof input === "object" && input !== null && typeof input.method === "string" && !(input instanceof URL) ? input : null;
    const url = String(request ? request.url : input);
    const method = String(init.method ?? request?.method ?? "GET").toUpperCase();
    const headers = new Headers(init.headers ?? request?.headers ?? void 0);
    const signal = init.signal ?? request?.signal ?? void 0;
    let body = init.body ?? null;
    if (body === null && request && method !== "GET" && method !== "HEAD") body = await request.text();
    else if (body !== null && typeof body !== "string") body = await new Response(body).text();
    return { url, method, headers, signal, body };
  }
  var DEADLINE_HEADER = "X-Sbmlsim-Deadline-Ms";
  var MAX_DEADLINE_MS = 2147483647;
  function deadlineOf(headers, fallback) {
    const text2 = headers.get(DEADLINE_HEADER);
    if (text2 === null) return fallback;
    const value = /^\s*\d{1,10}\s*$/.test(text2) ? Number(text2) : NaN;
    if (!(value <= MAX_DEADLINE_MS)) {
      throw new HttpError(422, `The header ${DEADLINE_HEADER} '${text2}' is no whole number of milliseconds from 0 to ${MAX_DEADLINE_MS}.`);
    }
    return value;
  }
  function readBody(text2) {
    let body;
    try {
      body = text2 === null || text2 === "" ? {} : JSON.parse(text2);
    } catch {
      throw new HttpError(422, "The body of a simulation is no JSON.");
    }
    if (body === null || typeof body !== "object" || Array.isArray(body)) {
      throw new HttpError(422, "The body of a simulation is no JSON object.");
    }
    const unknown = Object.keys(body).filter((key) => !REQUEST_FIELDS.has(key));
    if (unknown.length > 0) {
      throw new HttpError(422, `The body of a simulation has the unknown fields ${pyList(unknown.sort())}; its fields are ['draws', 'grid', 'values', 'variant'].`);
    }
    const mapping = (name) => {
      const value = body[name] ?? {};
      if (typeof value !== "object" || Array.isArray(value)) throw new HttpError(422, `The field '${name}' is no mapping of knob ids.`);
      for (const id of Object.keys(value)) {
        if (id.length > MAX_ID) throw new HttpError(422, `A knob id of the field '${name}' is longer than ${MAX_ID} characters.`);
      }
      return value;
    };
    const values = mapping("values");
    for (const [id, value] of Object.entries(values)) {
      if (typeof value !== "number" || !Number.isFinite(value)) {
        throw new HttpError(422, `The value of the knob '${id}' is no finite number.`);
      }
    }
    const grid = mapping("grid");
    for (const [id, n] of Object.entries(grid)) {
      if (Array.isArray(n)) {
        if (n.length < 1 || !n.every((value) => typeof value === "number" && Number.isFinite(value))) {
          throw new HttpError(422, `The values of the grid over the knob '${id}' are no list of finite numbers of at least one.`);
        }
        continue;
      }
      if (!Number.isInteger(n) || n < 1) throw new HttpError(422, `The points of the grid over the knob '${id}' are no whole number of at least 1.`);
    }
    const variant = body.variant ?? "";
    if (typeof variant !== "string" || variant.length > MAX_ID) {
      throw new HttpError(422, `The variant is no text of at most ${MAX_ID} characters.`);
    }
    const draws = body.draws ?? 0;
    if (!Number.isInteger(draws) || draws < 0) {
      throw new HttpError(422, `The draws of the uncertainty are no whole number of at least 0.`);
    }
    return { values, grid, variant, draws };
  }
  function readPopulationBody(text2) {
    let body;
    try {
      body = text2 === null || text2 === "" ? {} : JSON.parse(text2);
    } catch {
      throw new HttpError(422, "The body of a run of a population is no JSON.");
    }
    if (body === null || typeof body !== "object" || Array.isArray(body)) {
      throw new HttpError(422, "The body of a run of a population is no JSON object.");
    }
    const unknown = Object.keys(body).filter((key) => !POPULATION_FIELDS.has(key));
    if (unknown.length > 0) {
      throw new HttpError(422, `The body of a run of a population has the unknown fields ${pyList(unknown.sort())}; its fields are ['scan', 'values', 'variant'].`);
    }
    const values = body.values ?? {};
    if (typeof values !== "object" || Array.isArray(values)) throw new HttpError(422, "The field 'values' is no mapping of knob ids.");
    const ids = Object.keys(values);
    if (ids.length > MAX_KNOBS) throw new HttpError(422, `The field 'values' names ${ids.length} knobs, over the limit of ${MAX_KNOBS}.`);
    for (const id of ids) {
      if (id.length > MAX_ID) throw new HttpError(422, `A knob id of the field 'values' is longer than ${MAX_ID} characters.`);
      const value = values[id];
      if (value !== null && (typeof value !== "number" || !Number.isFinite(value))) {
        throw new HttpError(422, `The value of the knob '${id}' is no finite number or null.`);
      }
    }
    const scan = body.scan;
    if (typeof scan !== "number" || !Number.isFinite(scan)) throw new HttpError(422, "The value of the scan is no finite number.");
    const variant = body.variant ?? "";
    if (typeof variant !== "string" || variant.length > MAX_ID) {
      throw new HttpError(422, `The variant is no text of at most ${MAX_ID} characters.`);
    }
    return { values, scan, variant };
  }
  function checkLimits(values, grid, limits) {
    for (const [name, mapping] of [["values", values], ["grid", grid]]) {
      const n = Object.keys(mapping).length;
      if (n > limits.knobs) throw new HttpError(422, `The field '${name}' names ${n} knobs, over the limit of ${limits.knobs}.`);
    }
    let points = 1;
    for (const [id, given] of Object.entries(grid)) {
      const n = Array.isArray(given) ? given.length : given;
      if (n > limits.grid) throw new HttpError(422, `The grid of ${n} points over the knob '${id}' is over the limit of ${limits.grid} points of a request.`);
      points *= n;
    }
    if (points > limits.grid) {
      throw new HttpError(422, `The grid of ${points} points is over the limit of ${limits.grid} points of a request.`);
    }
  }
  function noValueOf(knob, value) {
    if (knob.kind === "choice") {
      const choices = knob.choices.map((choice) => choice.value);
      return choices.includes(value) ? "" : `none of the choices [${choices.join(", ")}]`;
    }
    if (knob.min != null && knob.max != null && !(knob.min <= value && value <= knob.max)) {
      return `outside the bounds [${knob.min}, ${knob.max}]`;
    }
    return "";
  }
  function checkKnobs(panelId, knobs, values, grid, run = null) {
    const ids = knobs.map((knob) => knob.id);
    const unknown = [.../* @__PURE__ */ new Set([...Object.keys(values), ...Object.keys(grid)])].filter((id) => !ids.includes(id)).sort();
    if (unknown.length > 0) {
      throw new HttpError(422, `${pyList(unknown)} are no knobs of the panel '${panelId}', which has ${pyList([...ids].sort())}.`);
    }
    if (run !== null) checkStepsGrid(panelId, run, grid);
    const byId = new Map(knobs.map((knob) => [knob.id, knob]));
    for (const [id, value] of Object.entries(values)) {
      const taken = noValueOf(byId.get(id), value);
      if (taken) throw new HttpError(422, `The value ${value} of the knob '${id}' of the panel '${panelId}' is ${taken}.`);
    }
    for (const [id, n] of Object.entries(grid)) {
      const knob = byId.get(id);
      if (Array.isArray(n)) {
        for (const value of n) {
          const taken = noValueOf(knob, value);
          if (taken) throw new HttpError(422, `The value ${value} of the grid over the knob '${id}' of the panel '${panelId}' is ${taken}.`);
        }
        const twice = [...new Set(n.filter((value, index) => n.indexOf(value) !== index))].sort((a, b) => a - b);
        if (twice.length > 0) {
          throw new HttpError(422, `The grid over the knob '${id}' of the panel '${panelId}' gives the values [${twice.join(", ")}] twice; a grid runs a value once.`);
        }
        continue;
      }
      if (knob.kind === "choice" && n !== knob.choices.length) {
        throw new HttpError(
          422,
          `A grid of ${n} points over the knob '${id}' of the panel '${panelId}' is none it runs: a grid over it runs its ${knob.choices.length} choices.`
        );
      }
    }
  }
  function populationState(id, knobs, axis, scanValues, values, scan) {
    const byId = new Map(knobs.map((knob) => [knob.id, knob]));
    const unknown = Object.keys(values).filter((knob) => !byId.has(knob)).sort();
    if (unknown.length > 0) {
      throw new HttpError(422, `${pyList(unknown)} are no knobs of the population panel '${id}', which has ${pyList([...byId.keys()].sort())}.`);
    }
    if (Object.hasOwn(values, axis)) {
      throw new HttpError(422, `The knob '${axis}' of the population panel '${id}' is the knob of its scan, whose value a run takes from the value of the scan.`);
    }
    if (!scanValues.includes(scan)) {
      throw new HttpError(422, `The value ${scan} of the scan of the knob '${axis}' of the population panel '${id}' is none of its values [${scanValues.join(", ")}].`);
    }
    for (const [knob, value] of Object.entries(values)) {
      if (value === null && !byId.get(knob).optional) {
        throw new HttpError(422, `The knob '${knob}' of the population panel '${id}' is not optional, so its value is never unknown (\`null\`).`);
      }
    }
    for (const [knob, value] of Object.entries(values)) {
      if (value === null) continue;
      const taken = noValueOf(byId.get(knob), value);
      if (taken) throw new HttpError(422, `The value ${value} of the knob '${knob}' of the panel '${id}' is ${taken}.`);
    }
    const numbers2 = {};
    const known = {};
    for (const knob of knobs) {
      const given = Object.hasOwn(values, knob.id) ? values[knob.id] : null;
      const has = given !== null;
      numbers2[knob.id] = knob.id === axis ? scan : has ? given : knob.default;
      if (knob.optional) known[knob.id] = has ? 1 : 0;
    }
    return { numbers: numbers2, known };
  }
  function abortable(promise, signal) {
    if (!signal) return promise;
    signal.throwIfAborted();
    return new Promise((resolve, reject) => {
      const onAbort = () => reject(signal.reason);
      signal.addEventListener("abort", onAbort, { once: true });
      promise.then(
        (value) => {
          signal.removeEventListener("abort", onAbort);
          resolve(value);
        },
        (error) => {
          signal.removeEventListener("abort", onAbort);
          reject(error);
        }
      );
    });
  }
  function product(axes) {
    let points = [[]];
    for (const axis of axes) {
      const next = [];
      for (const point of points) for (const value of axis.values) next.push([...point, value]);
      points = next;
    }
    return points;
  }
  function failedPoint(error) {
    return error instanceof EngineError || error instanceof DeadlineError;
  }
  function runSeed(run, id) {
    const seed = run.seed ?? null;
    if (seed === null) return null;
    const valid = typeof seed === "bigint" ? seed >= 0n && seed < 2n ** 64n : Number.isSafeInteger(seed) && seed >= 0;
    if (!valid) throw new Error(`the run of ${id} has the seed ${String(seed)}, not an integer of [0, 2^64)`);
    return BigInt(seed);
  }
  function pointSeed(seed, index) {
    return seed === null ? null : childSeed(seed, index).toString();
  }
  function checkSeed(info, seed, id) {
    if (seed !== null || info.draws.length === 0) return;
    throw new HttpError(
      422,
      `The panel '${id}' runs a model which draws ${info.draws.join(", ")} of distrib in its initial assignments, which every simulation draws from its seed: the panel declares no seed, give it one, \`PanelSimulation(seed=...)\` or the attribute \`seed\` of its \`simulation\`.`
    );
  }
  function seeded(request, seed) {
    return seed === null || seed === void 0 ? request : { ...request, seed: BigInt(seed) };
  }
  var Runs = class {
    constructor(maxBytes, maxEntries, maxInflight) {
      this.maxEntries = maxEntries;
      this.slots = new Slots(maxInflight);
      this.maxBytes = maxBytes;
      this.bytes = 0;
      this.inflight = /* @__PURE__ */ new Map();
      this.done = /* @__PURE__ */ new Map();
    }
    /**
     * The results of the run of `key` (one per point, `null` for a point which failed): a stored
     * one, a run in flight, or a new one of `start(signal)`, whose signal aborts when every
     * request which waits for it aborted or when the run failed. At most `maxInflight` runs
     * simulate at once; a new run beyond them waits for one to finish, in the order they were
     * asked for, and is joined while it waits as one which simulates.
     */
    get(key, start, signal) {
      signal?.throwIfAborted();
      const stored = this.done.get(key);
      if (stored) {
        this.done.delete(key);
        this.done.set(key, stored);
        return Promise.resolve(stored.results);
      }
      let entry = this.inflight.get(key);
      if (!entry) {
        const controller = new AbortController();
        entry = { controller, waiters: 0 };
        entry.promise = this.slots.run(() => start(controller.signal), controller.signal).then(
          (results) => {
            if (this.inflight.get(key) === entry) this.inflight.delete(key);
            this.store(key, results);
            return results;
          },
          (error) => {
            if (this.inflight.get(key) === entry) this.inflight.delete(key);
            controller.abort(error);
            throw error;
          }
        );
        entry.promise.catch(() => {
        });
        this.inflight.set(key, entry);
      }
      entry.waiters += 1;
      if (!signal) return entry.promise;
      return new Promise((resolve, reject) => {
        const onAbort = () => {
          entry.waiters -= 1;
          if (entry.waiters === 0) {
            if (this.inflight.get(key) === entry) this.inflight.delete(key);
            entry.controller.abort(signal.reason);
          }
          reject(signal.reason);
        };
        if (signal.aborted) {
          onAbort();
          return;
        }
        signal.addEventListener("abort", onAbort, { once: true });
        entry.promise.then(
          (results) => {
            signal.removeEventListener("abort", onAbort);
            resolve(results);
          },
          (error) => {
            signal.removeEventListener("abort", onAbort);
            reject(error);
          }
        );
      });
    }
    /** Keeps the results of a run, evicting the least recently used ones beyond the bound. */
    store(key, results) {
      if (results.some((result) => result === null)) return;
      const bytes = 256 + key.length * 2 + results.reduce((sum, result) => sum + 128 + result.values.byteLength + JSON.stringify(result.columns).length * 2, 0);
      if (bytes > this.maxBytes) return;
      const previous = this.done.get(key);
      if (previous) {
        this.bytes -= previous.bytes;
        this.done.delete(key);
      }
      this.done.set(key, { results, bytes });
      this.bytes += bytes;
      for (const [old, entry] of this.done) {
        if (this.bytes <= this.maxBytes && this.done.size <= this.maxEntries) break;
        this.done.delete(old);
        this.bytes -= entry.bytes;
      }
    }
  };
  var MAX_DOSES = 1e3;
  function doseTimes(interval, duration, end) {
    if (!(interval > 0)) return [];
    const until = duration === null || duration === void 0 ? end : Math.min(duration, end);
    const times = [];
    for (let k = 1; k <= MAX_DOSES; k += 1) {
      const time = k * interval;
      if (!(time < until)) break;
      times.push(time);
    }
    return times;
  }
  function doseChanges(run, state) {
    const changes = [];
    for (const dosing of run.dosing ?? []) {
      const dose = state[dosing.dose] * run.knobs[dosing.dose].factor;
      const interval = state[dosing.interval] * dosing.interval_factor;
      const duration = dosing.duration === null || dosing.duration === void 0 ? null : state[dosing.duration] * dosing.duration_factor;
      for (const time of doseTimes(interval, duration, run.end)) {
        changes.push({ time, values: [], increments: [[dosing.target, dose]] });
      }
    }
    return changes.sort((a, b) => a.time - b.time);
  }
  var MAP_CONTRACT = "mappanel/1";
  var LIVE_CONTRACT = "livefigure/2";
  var ONE_STATE = "A live figure runs one state of its knobs, without a grid and without draws.";
  var MAP_NO_DRAWS = "A map panel runs no draws of an uncertainty.";
  function gridTimes(start, end, points) {
    const step = (end - start) / points;
    const times = Array.from({ length: points + 1 }, (_, k) => k * step + start);
    times[points] = end;
    return times;
  }
  function hasChanges(run) {
    return (run.changes ?? []).length > 0 || (run.forms ?? []).length > 0;
  }
  function changeTimes(run) {
    const start = run.start ?? 0;
    const times = /* @__PURE__ */ new Set();
    for (const [time] of run.changes ?? []) if (time > start) times.add(time);
    for (const form of run.forms ?? []) if (form.time > start) times.add(form.time);
    return times;
  }
  function exactOutput(run) {
    return hasChanges(run) || (run.output ?? "grid") !== "grid";
  }
  function outputOf(run) {
    const output = run.output ?? "grid";
    if (output === "steps") return "integrator_steps";
    if (output === "times") return { times: [...run.times ?? []] };
    if (!hasChanges(run)) return { uniform: { steps: run.points } };
    const times = new Set(gridTimes(run.start ?? 0, run.end, run.points));
    for (const time of changeTimes(run)) times.add(time);
    return { times: [...times].sort((a, b) => a - b) };
  }
  function steadyStateOf(run) {
    const steadyState = run.steady_state;
    if (steadyState === null) return null;
    if (typeof steadyState !== "object" || Array.isArray(steadyState)) {
      throw new Error(`a run has the steady state ${JSON.stringify(steadyState)}, not null or an object`);
    }
    return { preinit: [], ...steadyState };
  }
  function stepTimes(run, result, rows) {
    const shift = run.x_shift;
    if (typeof shift !== "number") throw new Error(`a run has the shift ${JSON.stringify(shift)}, not a number`);
    const factor = run.x_factor ?? 1;
    const width = result.columns.length;
    return rows.map((r) => {
      const time = result.values[r * width];
      return (shift === 0 ? time : time + shift) * factor;
    });
  }
  function lastRowAt(times, at) {
    return times.lastIndexOf(at);
  }
  function checkStepsGrid(id, run, grid) {
    const knobs = Object.keys(grid).sort();
    if (knobs.length === 0 || (run.output ?? "grid") !== "steps") return;
    throw new HttpError(
      422,
      `The panel '${id}' outputs the steps of the integrator, whose times differ by the point, so it runs one point and no grid over ${pyList(knobs)}.`
    );
  }
  var COMPARISONS = {
    "<": (a, b) => a < b,
    "<=": (a, b) => a <= b,
    ">": (a, b) => a > b,
    ">=": (a, b) => a >= b,
    "==": (a, b) => a === b,
    "!=": (a, b) => a !== b
  };
  function truth(value) {
    return value !== 0;
  }
  var REDUCING = /* @__PURE__ */ Symbol("reducing");
  function evaluate(tree, scope) {
    if (typeof tree === "number") return tree;
    const [operator, a, b] = tree;
    switch (operator) {
      case "knob":
        return leaf(scope.state, tree);
      case "known":
        return leaf(scope.known, tree);
      case "draw":
        return leaf(scope.draws, tree);
      case "scalar":
        return leaf(scope.scalars, tree);
      case "sel": {
        const curve = scope.curves?.[a];
        if (curve === void 0) throw new Error(`a tree reads the selection ${a}, which its run has not`);
        if (typeof scope.row !== "number") throw new Error(`a tree reads the selection ${a} outside of a reduction`);
        const value = curve[scope.row];
        return value === null ? NaN : value;
      }
      case "neg":
        return -evaluate(a, scope);
      case "+":
        return evaluate(a, scope) + evaluate(b, scope);
      case "-":
        return evaluate(a, scope) - evaluate(b, scope);
      case "*":
        return evaluate(a, scope) * evaluate(b, scope);
      case "/":
        return evaluate(a, scope) / evaluate(b, scope);
      case "^":
        return numpyPower(evaluate(a, scope), evaluate(b, scope));
      case "fn": {
        const fn = TREE_FUNCTIONS[a];
        if (!fn) throw new Error(`a tree calls the function ${a}`);
        return fn(...tree.slice(2).map((argument) => evaluate(argument, scope)));
      }
      case "!":
        return truth(evaluate(a, scope)) ? 0 : 1;
      case "&&":
        return truth(evaluate(a, scope)) && truth(evaluate(b, scope)) ? 1 : 0;
      case "||":
        return truth(evaluate(a, scope)) || truth(evaluate(b, scope)) ? 1 : 0;
      case "piecewise": {
        const parts = tree.slice(1);
        if (parts.length % 2 !== 1) throw new Error(`a tree has a piecewise of ${parts.length} parts`);
        for (let k = 0; k + 1 < parts.length; k += 2) {
          if (truth(evaluate(parts[k + 1], scope))) return evaluate(parts[k], scope);
        }
        return evaluate(parts[parts.length - 1], scope);
      }
      case "at":
      case "max":
      case "min":
      case "loglinear_intercept":
      case "loglinear_slope":
        return reduced(tree, scope);
      default: {
        const compare = COMPARISONS[operator];
        if (compare) return compare(evaluate(a, scope), evaluate(b, scope)) ? 1 : 0;
        throw new Error(`a tree has the operator ${operator}`);
      }
    }
  }
  function leaf(values, [kind, name]) {
    const number2 = values?.[name];
    if (typeof number2 !== "number") throw new Error(`a tree reads the ${kind} ${name}, which has no value`);
    return number2;
  }
  function reduced(tree, scope) {
    const [operator, x, t0, t1] = tree;
    if (scope[REDUCING]) throw new Error(`a tree has the reduction ${operator} inside of a reduction`);
    const times = scope.times;
    if (times === void 0) throw new Error(`a tree has the reduction ${operator}, which needs the times of its run`);
    const inner = { ...scope, [REDUCING]: true, row: 0 };
    const at = (row) => {
      inner.row = row;
      return evaluate(x, inner);
    };
    if (operator === "at") {
      const row = lastRowAt(times, t0);
      if (row < 0) throw new Error(`the time ${t0} of at is no output time of the run`);
      return at(row);
    }
    if (operator === "max" || operator === "min") {
      const larger = operator === "max";
      let extreme = NaN;
      for (let row = 0; row < times.length; row += 1) {
        if (!Number.isFinite(times[row])) continue;
        const value = at(row);
        if (Number.isNaN(value)) continue;
        if (Number.isNaN(extreme) || (larger ? value > extreme : value < extreme)) extreme = value;
      }
      return extreme + 0;
    }
    let n = 0;
    let st = 0;
    let sl = 0;
    let stt = 0;
    let stl = 0;
    for (let row = 0; row < times.length; row += 1) {
      const t = times[row];
      if (!(t0 <= t && t <= t1)) continue;
      const value = at(row);
      if (!(Number.isFinite(value) && value > 0)) continue;
      const log = Math.log(value);
      n += 1;
      st += t;
      sl += log;
      stt += t * t;
      stl += t * log;
    }
    if (n < 3) return NaN;
    const slope = (n * stl - st * sl) / (n * stt - st * st);
    return operator === "loglinear_slope" ? slope : Math.exp((sl - slope * st) / n);
  }
  function formApplies(form, state) {
    if (!Object.entries(form.at ?? {}).every(([knob, value]) => state[knob] === value)) return false;
    const when = form.when ?? null;
    return when === null || truth(evaluate(when, { state }));
  }
  function conditionalForm(form) {
    return Object.keys(form.at ?? {}).length > 0 || (form.when ?? null) !== null;
  }
  function changesOf(run, state) {
    const byTime = /* @__PURE__ */ new Map();
    const at = (time) => {
      if (!byTime.has(time)) byTime.set(time, { time, values: [], increments: [] });
      return byTime.get(time);
    };
    for (const [time, target, value] of run.changes ?? []) at(time).values.push([target, value]);
    const scope = { state };
    for (const form of run.forms ?? []) {
      if (!formApplies(form, state)) continue;
      const change = at(form.time);
      change.forms ??= [];
      change.forms.push({
        target: form.target,
        constant: evaluate(form.constant, scope),
        terms: form.terms.map(([selection, factor]) => [selection, evaluate(factor, scope)])
      });
    }
    for (const change of doseChanges(run, state)) at(change.time).increments.push(...change.increments);
    return [...byTime.values()].sort((a, b) => a.time - b.time);
  }
  var TREE_FUNCTIONS = {
    exp: Math.exp,
    log: Math.log,
    log10: Math.log10,
    log2: Math.log2,
    sqrt: Math.sqrt,
    abs: Math.abs,
    sign: (x) => Number.isNaN(x) ? NaN : x > 0 ? 1 : x < 0 ? -1 : 0,
    sin: Math.sin,
    cos: Math.cos,
    tan: Math.tan,
    sinh: Math.sinh,
    cosh: Math.cosh,
    tanh: Math.tanh,
    arcsin: Math.asin,
    arccos: Math.acos,
    arctan: Math.atan,
    arcsinh: Math.asinh,
    arccosh: Math.acosh,
    arctanh: Math.atanh,
    // as numpy: the second operand unless the first is smaller (larger) or NaN, so NaN propagates
    // and of two equal zeros the second one is the value, `minimum(0, -0)` is -0 and
    // `minimum(-0, 0)` is 0, which `Math.min` does not give
    minimum: (a, b) => a < b || Number.isNaN(a) ? a : b,
    maximum: (a, b) => a > b || Number.isNaN(a) ? a : b
  };
  function numpyPower(a, b) {
    if (a === 1 || b === 0) return 1;
    if (a === -1 && (b === Infinity || b === -Infinity)) return 1;
    return a ** b;
  }
  function bindingValues(recipe, curves, state, rows) {
    const out = new Array(rows);
    const scope = { state, curves, row: 0 };
    for (let row = 0; row < rows; row += 1) {
      scope.row = row;
      let value = evaluate(recipe.tree, scope);
      if (recipe.factor !== 1) value *= recipe.factor;
      out[row] = Number.isFinite(value) ? value : null;
    }
    return out;
  }
  function curveValue(spec, value) {
    const scaled = value * spec.factor;
    const conversion = spec.conversion;
    if (conversion === void 0 || conversion === null) return scaled;
    const product2 = scaled * conversion.factor;
    return conversion.offset === 0 ? product2 : product2 + conversion.offset;
  }
  function knobValue(spec, value, id = "") {
    const offset = spec.offset;
    if (typeof offset !== "number") {
      const knob = id === "" ? "the knob" : `the knob ${id}`;
      throw new Error(`${knob} has no offset, a bundle of sbmlsim before 0.60.1: export the bundle again`);
    }
    return offset === 0 ? value * spec.factor : value * spec.factor + offset;
  }
  function preinitOf(run, knobs, state, id) {
    const preinit = new Map(run.preinit ?? []);
    for (const knob of knobs) {
      const spec = run.knobs?.[knob.id];
      if (!spec) throw new Error(`the run of ${id} has no knob ${knob.id}`);
      if (spec.target !== null && spec.target !== void 0) preinit.set(spec.target, knobValue(spec, state[knob.id], knob.id));
      if (spec.parameter !== null && spec.parameter !== void 0) preinit.set(spec.parameter, state[knob.id]);
    }
    return [...preinit].sort(([a], [b]) => a < b ? -1 : a > b ? 1 : 0);
  }
  function stateOf(knobs, values) {
    const state = {};
    for (const knob of knobs) state[knob.id] = values[knob.id] ?? knob.default;
    return state;
  }
  function hashedSettings(bundleData, key) {
    const entry = bundleData.models[key];
    return { settings: entry.settings, absolute_tolerances: entry.absolute_tolerances ?? {} };
  }
  function provenanceOf(bundleData, model, id, run, started) {
    const finished = globalThis.performance?.now() ?? Date.now();
    return {
      model,
      panel: id,
      model_sha256: run?.model_sha256 ?? "",
      variant: run?.variant ?? null,
      engine: ENGINE,
      sbmlsim: bundleData.sbmlsim,
      seconds: (finished - started) / 1e3,
      created: (/* @__PURE__ */ new Date()).toISOString()
    };
  }
  function rowsOfRun(run, result) {
    if (!exactOutput(run)) return outputRows(result);
    const every = Array.from({ length: result.nRows }, (_, r2) => r2);
    const output = outputOf(run);
    const conditional = (run.forms ?? []).some(conditionalForm);
    if (!conditional || output === "integrator_steps") return every;
    const width = result.columns.length;
    const time = (r2) => result.values[r2 * width];
    const doubled = changeTimes(run);
    const rows = [];
    let r = 0;
    for (const t of output.times) {
      if (doubled.has(t) && !(r + 1 < result.nRows && time(r + 1) === t)) {
        rows.push(r, r);
        r += 1;
      } else if (doubled.has(t)) {
        rows.push(r, r + 1);
        r += 2;
      } else {
        rows.push(r);
        r += 1;
      }
    }
    if (r !== result.nRows) throw new Error(`a run outputs ${result.nRows} rows, its times ${r}`);
    return rows;
  }
  function outputRows(result) {
    if (result.columns[0] !== "time") throw new Error(`a result has the first column ${result.columns[0]}, not time`);
    const width = result.columns.length;
    const time = (r) => result.values[r * width];
    const rows = [];
    for (let r = 0; r < result.nRows; r += 1) {
      if (r + 1 < result.nRows && time(r + 1) === time(r)) continue;
      rows.push(r);
    }
    return rows;
  }
  function resolveDraws(panel, uncertainty, asked) {
    if (!uncertainty || asked === 0) return 0;
    const max = uncertainty.max_draws ?? (uncertainty.draws ?? []).length;
    if (max > MAX_DRAWS) {
      throw new Error(`the panel ${panel} carries ${max} draws of its uncertainty, more than ${MAX_DRAWS}`);
    }
    if (asked > max) {
      throw new HttpError(422, `The panel '${panel}' carries ${max} draws of its uncertainty, ${asked} were asked for.`);
    }
    return asked;
  }
  function percentile(sample, share) {
    const sorted = sample.filter((one) => one !== null && one !== void 0 && Number.isFinite(one)).sort((a, b) => a - b);
    if (sorted.length === 0) return null;
    const at = share * (sorted.length - 1);
    const low = Math.floor(at);
    const high = Math.ceil(at);
    return sorted[low] + (at - low) * (sorted[high] - sorted[low]);
  }
  function checkNoises(bundleData) {
    for (const [variant, answers] of Object.entries(bundleData.answers)) {
      for (const [id, entry] of Object.entries(answers?.panels ?? {})) {
        const noise = entry?.run?.uncertainty?.noise;
        if (noise === void 0) continue;
        if (noise === null || typeof noise !== "object" || Array.isArray(noise)) {
          throw new Error(`the noise of the uncertainty of the panel ${id} of the variant '${variant}' is no object`);
        }
        const curveIds = (entry.declaration?.curves ?? []).map((curve) => curve.id);
        for (const [curve, one] of Object.entries(noise)) {
          if (!curveIds.includes(curve)) {
            throw new Error(`the noise of the uncertainty of the panel ${id} names the curve ${curve}, which the panel has not`);
          }
          if ((entry.run.curves?.[curve]?.conversion ?? null) !== null) {
            throw new Error(`the noise of the uncertainty of the panel ${id} is of the curve ${curve}, which converts its values`);
          }
          checkNoise(one);
        }
      }
    }
  }
  function checkVariant(bundleData) {
    const { answers, variant } = bundleData;
    if (answers === null || typeof answers !== "object" || Array.isArray(answers)) {
      throw new Error("the bundle has no answers");
    }
    if (typeof variant !== "string" || variant === "") {
      throw new Error("the bundle names no variant whose answers a request without a variant gets");
    }
    if (!Object.hasOwn(answers, variant)) {
      throw new Error(`the variant '${variant}' of the bundle has no answers; its variants are ${pyList(Object.keys(answers).sort())}`);
    }
    if (Object.hasOwn(answers, "")) {
      throw new Error(`the bundle has answers of the key "", which a request without a variant gets from its variant '${variant}'`);
    }
  }
  function createPanelEndpoint(options) {
    const {
      bundle,
      runtime = {
        engine: new URL("./runtime/engine.wasm", "https://sbmlsim-core.invalid/"),
        mathlib: new URL("./runtime/mathlib.wasm", "https://sbmlsim-core.invalid/")
      },
      workers = defaultWorkers(),
      createWorker,
      pool: givenPool = null,
      fetch: load2 = (url) => globalThis.fetch(url),
      maxRunBytes = MAX_RUN_BYTES,
      maxRunEntries = 128,
      maxInflightRuns = 32,
      maxQueuedSimulations = MAX_QUEUED_SIMULATIONS,
      deadlineMs,
      onError = (failure) => globalThis.console?.error(`sbmlsim-core panel endpoint: ${failure.status} ${failure.detail}`)
    } = options;
    if (onError !== null && typeof onError !== "function") throw new Error("onError must be a function or null");
    if (bundle === void 0 || bundle === null) throw new Error("createPanelEndpoint needs the URL of a bundle");
    const bundleUrl = new URL(String(bundle), globalThis.location?.href);
    for (const [name, value] of Object.entries({ maxRunBytes, maxRunEntries, maxInflightRuns, maxQueuedSimulations })) {
      if (!Number.isSafeInteger(value) || value < 1) throw new Error(`${name} must be a positive safe integer`);
    }
    if (deadlineMs !== void 0 && !(Number.isInteger(deadlineMs) && deadlineMs >= 0 && deadlineMs <= MAX_DEADLINE_MS)) {
      throw new Error(`deadlineMs must be a whole number from 0 to ${MAX_DEADLINE_MS}`);
    }
    const runs = new Runs(maxRunBytes, maxRunEntries, maxInflightRuns);
    const models = /* @__PURE__ */ new Map();
    const compiledModels = /* @__PURE__ */ new Map();
    let loading = null;
    let ownPool = null;
    let closed = false;
    const bytesOf3 = async (url) => {
      const response = await load2(url);
      if (!response.ok) throw new Error(`${url} answers ${response.status}`);
      return new Uint8Array(await response.arrayBuffer());
    };
    const runtimeModule = async (source) => source instanceof WebAssembly.Module || ArrayBuffer.isView(source) || source instanceof ArrayBuffer ? source : bytesOf3(new URL(String(source), globalThis.location?.href));
    let noiseMath = null;
    const noiseMathOf = () => {
      if (!noiseMath) {
        noiseMath = runtimeModule(runtime.mathlib).then(createNoiseMath);
        noiseMath.catch(() => {
          noiseMath = null;
        });
      }
      return noiseMath;
    };
    const loaded = () => {
      if (!loading) {
        loading = (async () => {
          const response = await load2(bundleUrl);
          if (!response.ok) throw new Error(`${bundleUrl} answers ${response.status}`);
          const data = parseJson(await response.text());
          if (data?.contract !== BUNDLE_CONTRACT) {
            throw new Error(`the bundle is of the contract ${data?.contract}, not ${BUNDLE_CONTRACT}`);
          }
          checkVariant(data);
          checkNoises(data);
          let pool = givenPool;
          if (!pool) {
            const [engine, mathlib] = await Promise.all([runtimeModule(runtime.engine), runtimeModule(runtime.mathlib)]);
            if (closed) throw new Error("the endpoint is closed");
            ownPool = await createPool({ engine, mathlib, workers, ...createWorker ? { createWorker } : {} });
            if (closed) ownPool.close();
            pool = ownPool;
          }
          return { bundle: data, pool };
        })();
        loading.catch(() => {
          loading = null;
        });
      }
      return loading;
    };
    const compiledOf = (pool, compiled) => {
      const dir = new URL(`${String(compiled).replace(/\/+$/, "")}/`, bundleUrl);
      let model = compiledModels.get(dir.href);
      if (!model) {
        model = (async () => {
          const [wasm, text2] = await Promise.all([
            bytesOf3(new URL("model.wasm", dir)),
            bytesOf3(new URL("model.json", dir)).then((bytes) => new TextDecoder().decode(bytes))
          ]);
          const description = JSON.parse(text2);
          const poolKey = dir.href;
          if (!pool.hasModel(poolKey)) {
            await pool.addModel(poolKey, wasm, text2).catch((error) => {
              if (!pool.hasModel(poolKey)) throw error;
            });
          }
          return { poolKey, description };
        })();
        model.catch(() => compiledModels.delete(dir.href));
        compiledModels.set(dir.href, model);
      }
      return model;
    };
    const modelOf = (bundleData, pool, key) => {
      let model = models.get(key);
      if (!model) {
        model = (async () => {
          const entry = bundleData.models?.[key];
          if (!entry) throw new Error(`the bundle has no model ${key}`);
          const { poolKey, description } = await compiledOf(pool, entry.compiled);
          const settings = { ...entry.settings };
          const tolerances = entry.absolute_tolerances ?? {};
          if (Object.keys(tolerances).length > 0) {
            const scalar = settings.absolute_tolerance?.scalar;
            settings.absolute_tolerance = {
              per_state: description.states.map((state) => {
                const value = tolerances[state.id] ?? scalar;
                if (typeof value !== "number") {
                  throw new Error(`the model ${key} has no absolute tolerance of its state ${state.id}`);
                }
                return value;
              })
            };
          }
          return { poolKey, selections: entry.selections, settings, draws: description.draws ?? [] };
        })();
        model.catch(() => models.delete(key));
        models.set(key, model);
      }
      return model;
    };
    const answersOf = (bundleData, model, variant) => {
      if (variant.length > MAX_ID) throw new HttpError(422, `The variant is no text of at most ${MAX_ID} characters.`);
      const key = variant === "" ? bundleData.variant : variant;
      if (!Object.hasOwn(bundleData.answers, key)) {
        const variants = Object.keys(bundleData.answers).sort();
        throw new HttpError(422, `The model '${model}' has no variant '${variant}'; its variants are ${pyList(variants)}.`);
      }
      return bundleData.answers[key];
    };
    const panelOf = (bundleData, model, panel, variant) => {
      const answer = answersOf(bundleData, model, variant).panels?.[panel];
      if (!answer) {
        const within = variant === "" ? "" : ` in its variant '${variant}'`;
        throw new HttpError(404, `'${panel}' is no panel of the model '${model}'${within}.`);
      }
      if (answer.declaration?.contract !== PANEL_CONTRACT) {
        throw new Error(`the panel ${panel} is declared in the contract ${answer.declaration?.contract}, not ${PANEL_CONTRACT}`);
      }
      return answer;
    };
    const pointsRunner = (pool, info, run, list, jobs) => async (runSignal) => {
      const slots = simulationSlots(pool, maxQueuedSimulations);
      const output = outputOf(run);
      const steadyState = steadyStateOf(run);
      return Promise.all(
        list.map(
          ({ preinit, changes, seed }) => slots.run(() => {
            const request = seeded(
              {
                contract: "simulation/1",
                start: run.start,
                end: run.end,
                output,
                preinit,
                changes,
                steady_state: steadyState,
                selections: info.selections,
                settings: info.settings
              },
              seed
            );
            return pool.simulate(info.poolKey, request, { ...jobs, signal: runSignal }).catch((error) => {
              if (failedPoint(error)) return null;
              throw error;
            });
          }, runSignal)
        )
      );
    };
    const simulate = async (bundleData, pool, model, panel, text2, signal, jobs) => {
      const started = globalThis.performance?.now() ?? Date.now();
      const { values, grid, variant, draws } = readBody(text2);
      const answer = panelOf(bundleData, model, panel, variant);
      const declaration = answer.declaration;
      checkLimits(values, grid, { ...DEFAULT_LIMITS, ...declaration.limits });
      const knobs = declaration.axes ?? [];
      const run = answer.run;
      checkKnobs(panel, knobs, values, grid, run);
      const asked = resolveDraws(panel, run.uncertainty, draws);
      const info = await abortable(modelOf(bundleData, pool, run.model), signal);
      const seed = runSeed(run, `the panel ${panel}`);
      checkSeed(info, seed, panel);
      const axes = knobs.filter((knob) => knob.id in grid).map((knob) => ({
        id: knob.id,
        label: knob.label,
        unit: run.knobs?.[knob.id]?.unit ?? null,
        values: Array.isArray(grid[knob.id]) ? [...grid[knob.id]] : knobValues(knob, grid[knob.id])
      }));
      const fixed = {};
      for (const knob of knobs) if (!(knob.id in grid)) fixed[knob.id] = values[knob.id] ?? knob.default;
      const points = product(axes).map((point, g) => {
        const state = { ...fixed };
        axes.forEach((axis, i) => {
          state[axis.id] = point[i];
        });
        return {
          preinit: preinitOf(run, knobs, state, `the panel ${panel}`),
          changes: changesOf(run, state),
          seed: pointSeed(seed, g)
        };
      });
      const output = outputOf(run);
      const runner = (list) => pointsRunner(pool, info, run, list, jobs);
      const rowsOf = (list) => {
        const out = {};
        const failedAt = [];
        for (const curve of declaration.curves ?? []) out[curve.id] = [];
        list.forEach((result, index) => {
          if (result === null) failedAt.push(index);
          const rows = result === null ? [] : rowsOfRun(run, result);
          if (result !== null && run.x !== null && rows.length !== run.x.length) {
            throw new Error(`the run of the panel ${panel} has ${rows.length} rows, its x ${run.x.length}`);
          }
          for (const curve of declaration.curves ?? []) {
            const spec = run.curves?.[curve.id];
            if (!spec) throw new Error(`the run of the panel ${panel} has no curve ${curve.id}`);
            if (result === null) {
              out[curve.id].push((run.x ?? []).map(() => null));
              continue;
            }
            const width = result.columns.length;
            const column = result.columns.indexOf(spec.selection);
            if (column < 0) throw new Error(`the model ${run.model} does not select ${spec.selection}`);
            const row = new Array(rows.length);
            rows.forEach((r, i) => {
              const value = curveValue(spec, result.values[r * width + column]);
              row[i] = Number.isFinite(value) ? value : null;
            });
            out[curve.id].push(row);
          }
        });
        return { curves: out, failed: failedAt };
      };
      const runKey = JSON.stringify([run.model, run.start, run.end, run.points, output, run.steady_state, points]);
      const results = await runs.get(runKey, runner(points), signal);
      const { curves, failed } = rowsOf(results);
      const integrated = results.find((result) => result !== null);
      const x = run.x ?? (integrated === void 0 ? [] : stepTimes(run, integrated, rowsOfRun(run, integrated)));
      const uncertaintyOf = async () => {
        if (asked === 0) return null;
        const vectors = (run.uncertainty.draws ?? []).slice(0, asked);
        const parameters = run.uncertainty.parameters ?? [];
        const level = run.uncertainty.level ?? 0.9;
        const low = (1 - level) / 2;
        const high = (1 + level) / 2;
        const curveIds = (declaration.curves ?? []).map((curve) => curve.id);
        const noise = run.uncertainty.noise ?? {};
        const math = Object.keys(noise).length > 0 ? await noiseMathOf() : null;
        const ofPoint = async (point, g) => {
          const drawPoints = vectors.map((vector, d) => {
            const preinit = new Map(point.preinit);
            parameters.forEach((id, k) => preinit.set(id, vector[k]));
            return {
              preinit: [...preinit].sort(([a], [b]) => a < b ? -1 : a > b ? 1 : 0),
              changes: point.changes,
              seed: pointSeed(seed, g * asked + d)
            };
          });
          const drawKey = JSON.stringify([run.model, run.start, run.end, run.points, output, run.steady_state, drawPoints]);
          const drawn = rowsOf(await runs.get(drawKey, runner(drawPoints), signal));
          const band2 = {};
          for (const id of curveIds) {
            const sample = drawn.curves[id];
            const ends = { low: new Array(run.x.length), high: new Array(run.x.length) };
            for (let t = 0; t < run.x.length; t += 1) {
              const column = sample.map((row) => row[t]);
              ends.low[t] = percentile(column, low);
              ends.high[t] = percentile(column, high);
            }
            band2[id] = ends;
          }
          const prediction2 = {};
          for (const id of Object.keys(noise)) {
            await new Promise((resolve) => setTimeout(resolve, 0));
            const [lower, upper] = predictionBand(noise[id], drawn.curves[id], [low, high], math);
            prediction2[id] = { low: lower, high: upper };
          }
          return { band: band2, prediction: prediction2, failed: drawn.failed, curves: points.length === 1 ? drawn.curves : null };
        };
        const perPoint = await Promise.all(points.map(ofPoint));
        const band = {};
        for (const id of curveIds) band[id] = perPoint.map((one) => one.band[id]);
        const prediction = {};
        for (const id of Object.keys(noise)) prediction[id] = perPoint.map((one) => one.prediction[id]);
        return {
          draws: asked,
          fit: run.uncertainty.fit ?? "",
          level,
          band,
          noise,
          prediction,
          ...points.length === 1 ? { curves: perPoint[0].curves } : {},
          // the index of a failed draw in the draws of every point one after another
          failed: perPoint.flatMap((one, p) => one.failed.map((d) => p * asked + d))
        };
      };
      const uncertainty = await uncertaintyOf();
      const resolvedValues = {};
      for (const knob of knobs) if (!(knob.id in grid)) resolvedValues[knob.id] = fixed[knob.id];
      const resolvedGrid = {};
      for (const knob of knobs) if (knob.id in grid) resolvedGrid[knob.id] = grid[knob.id];
      const specHash = await sha256Hex(
        canonicalJson({
          contract: PANEL_CONTRACT,
          model,
          panel,
          variant,
          declaration,
          model_sha256: run.model_sha256,
          values: resolvedValues,
          grid: resolvedGrid,
          draws: asked,
          engine: ENGINE,
          settings: hashedSettings(bundleData, run.model)
        })
      );
      return {
        contract: PANEL_CONTRACT,
        spec_hash: specHash,
        x,
        dims: axes,
        curves,
        units: run.units,
        provenance: provenanceOf(bundleData, model, panel, run, started),
        status: { ok: failed.length === 0, points: results.length, failed },
        ...uncertainty === null ? {} : { uncertainty }
      };
    };
    const partOf = (bundleData, model, kind, id, variant) => {
      const answer = answersOf(bundleData, model, variant)[kind === "map" ? "maps" : "figures"]?.[id];
      if (!answer) {
        const within = variant === "" ? "" : ` in its variant '${variant}'`;
        const what = kind === "map" ? "map panel" : "live figure";
        throw new HttpError(404, `'${id}' is no ${what} of the model '${model}'${within}.`);
      }
      const contract = kind === "map" ? MAP_CONTRACT : LIVE_CONTRACT;
      if (answer.declaration?.contract !== contract) {
        throw new Error(`the ${kind} ${id} is declared in the contract ${answer.declaration?.contract}, not ${contract}`);
      }
      return answer;
    };
    const runState = async (bundleData, pool, id, run, knobs, values, signal, jobs, index = 0) => {
      const info = await abortable(modelOf(bundleData, pool, run.model), signal);
      const seed = runSeed(run, id);
      checkSeed(info, seed, id);
      const state = stateOf(knobs, values);
      const point = { preinit: preinitOf(run, knobs, state, id), changes: changesOf(run, state), seed: pointSeed(seed, index) };
      const key = JSON.stringify([run.model, run.start ?? 0, run.end, run.points, outputOf(run), run.steady_state, [point]]);
      const slots = simulationSlots(pool, maxQueuedSimulations);
      const [result] = await runs.get(
        key,
        (runSignal) => slots.run(
          () => pool.simulate(
            info.poolKey,
            seeded(
              {
                contract: "simulation/1",
                start: run.start ?? 0,
                end: run.end,
                output: outputOf(run),
                preinit: point.preinit,
                changes: point.changes,
                steady_state: steadyStateOf(run),
                selections: info.selections,
                settings: info.settings
              },
              point.seed
            ),
            { ...jobs, signal: runSignal }
          ),
          runSignal
        ).then(
          (one) => [one],
          (error) => {
            if (failedPoint(error)) return [null];
            throw error;
          }
        ),
        signal
      );
      return result;
    };
    const curvesOfRun = (id, run, result, ids) => {
      const curves = {};
      if (result === null) {
        for (const curve of ids) curves[curve] = (run.x ?? []).map(() => null);
        return { x: run.x ?? [], curves };
      }
      if (result.columns[0] !== "time") throw new Error(`a result has the first column ${result.columns[0]}, not time`);
      const width = result.columns.length;
      const rows = rowsOfRun(run, result);
      if (run.x !== null && run.x !== void 0 && rows.length !== run.x.length) {
        throw new Error(`the run of ${id} has ${rows.length} rows, its x ${run.x.length}`);
      }
      const x = run.x ?? stepTimes(run, result, rows);
      for (const curve of ids) {
        const spec = run.curves?.[curve];
        if (!spec) throw new Error(`the run of ${id} has no curve ${curve}`);
        const column = result.columns.indexOf(spec.selection);
        if (column < 0) throw new Error(`the model ${run.model} does not select ${spec.selection}`);
        curves[curve] = rows.map((r) => {
          const value = curveValue(spec, result.values[r * width + column]);
          return Number.isFinite(value) ? value : null;
        });
      }
      return { x, curves };
    };
    const readState = (text2, declaration, id) => {
      const { values, grid, variant, draws } = readBody(text2);
      if (Object.keys(grid).length > 0 || draws > 0) throw new HttpError(422, ONE_STATE);
      checkLimits(values, {}, { ...DEFAULT_LIMITS, ...declaration?.limits });
      return { values, variant };
    };
    const simulateMap = async (bundleData, pool, model, id, text2, signal, jobs) => {
      const started = globalThis.performance?.now() ?? Date.now();
      const { values, grid, variant, draws } = readBody(text2);
      const answer = partOf(bundleData, model, "map", id, variant);
      if (draws > 0) throw new HttpError(422, MAP_NO_DRAWS);
      checkLimits(values, grid, { ...DEFAULT_LIMITS, ...answer.declaration?.limits });
      const knobs = answer.declaration.axes ?? [];
      const run = answer.run;
      checkKnobs(id, knobs, values, grid, run);
      const axes = knobs.filter((knob) => knob.id in grid).map((knob) => ({
        id: knob.id,
        label: knob.label,
        unit: run.knobs?.[knob.id]?.unit ?? null,
        values: Array.isArray(grid[knob.id]) ? [...grid[knob.id]] : knobValues(knob, grid[knob.id])
      }));
      const fixed = {};
      for (const knob of knobs) if (!(knob.id in grid)) fixed[knob.id] = values[knob.id] ?? knob.default;
      const states = product(axes).map((point) => {
        const state = { ...fixed };
        axes.forEach((axis, i) => {
          state[axis.id] = point[i];
        });
        return state;
      });
      const results = await Promise.all(states.map((state, g) => runState(bundleData, pool, id, run, knobs, state, signal, jobs, g)));
      const ids = Object.keys(run.curves ?? {});
      const runsOf = results.map((result) => curvesOfRun(id, run, result, ids));
      const failed = results.flatMap((result, index) => result === null ? [index] : []);
      const resolved = stateOf(
        knobs.filter((knob) => !(knob.id in grid)),
        fixed
      );
      const resolvedGrid = {};
      for (const knob of knobs) if (knob.id in grid) resolvedGrid[knob.id] = grid[knob.id];
      const specHash = await sha256Hex(
        canonicalJson({
          contract: MAP_CONTRACT,
          model,
          panel: id,
          variant,
          declaration: answer.declaration,
          model_sha256: run.model_sha256,
          values: resolved,
          // a run of one state hashes as it did before a map took a grid
          ...axes.length > 0 ? { grid: resolvedGrid } : {},
          engine: ENGINE,
          settings: hashedSettings(bundleData, run.model)
        })
      );
      return {
        contract: PANEL_CONTRACT,
        spec_hash: specHash,
        x: runsOf[0]?.x ?? [],
        dims: axes,
        curves: Object.fromEntries(ids.map((curve) => [curve, runsOf.map((one) => one.curves[curve])])),
        units: run.units,
        provenance: provenanceOf(bundleData, model, id, run, started),
        status: { ok: failed.length === 0, points: states.length, failed }
      };
    };
    const pointsElement = (id, answer, binding, keys, results, read, state) => {
      const recipe = answer.bindings?.[binding.element];
      if (!recipe) throw new Error(`the live figure ${id} has no formulas of the element ${binding.element}`);
      const x = [];
      const y = [];
      for (const key of binding.points) {
        const k = keys.indexOf(key);
        if (k < 0 || !answer.runs[key]) throw new Error(`the live figure ${id} has no run ${key}`);
        const at = results[k] === null ? -1 : lastRowAt(read[key].x, binding.at);
        if (at < 0) {
          x.push(null);
          y.push(null);
          continue;
        }
        const one = Object.fromEntries(Object.entries(read[key].curves).map(([curve, values]) => [curve, [values[at]]]));
        x.push(bindingValues(recipe.x, one, state, 1)[0]);
        y.push(bindingValues(recipe.y, one, state, 1)[0]);
      }
      return { simulation: null, points: binding.points, x, y, x_unit: recipe.x.unit ?? null, unit: recipe.y.unit ?? null };
    };
    const simulateFigure = async (bundleData, pool, model, id, text2, signal, jobs) => {
      const started = globalThis.performance?.now() ?? Date.now();
      const { variant } = readBody(text2);
      const answer = partOf(bundleData, model, "figure", id, variant);
      const { values } = readState(text2, answer.declaration, id);
      const declaration = answer.declaration;
      const knobs = declaration.axes ?? [];
      checkKnobs(id, knobs, values, {});
      const keys = Object.keys(answer.runs ?? {});
      const bindings = declaration.bindings ?? [];
      const results = await Promise.all(
        keys.map((key) => runState(bundleData, pool, `${id}/${key}`, answer.runs[key], knobs, values, signal, jobs))
      );
      const read = {};
      keys.forEach((key, k) => {
        const run = answer.runs[key];
        read[key] = curvesOfRun(`${id}[${key}]`, run, results[k], Object.keys(run.curves ?? {}));
      });
      const state = stateOf(knobs, values);
      const elements = {};
      for (const binding of bindings) {
        if (binding.simulation === null) {
          elements[binding.element] = pointsElement(id, answer, binding, keys, results, read, state);
          continue;
        }
        const run = answer.runs[binding.simulation];
        if (!run) throw new Error(`the live figure ${id} has no run ${binding.simulation}`);
        const recipe = answer.bindings?.[binding.element];
        if (!recipe) throw new Error(`the live figure ${id} has no formulas of the element ${binding.element}`);
        const { x, curves } = read[binding.simulation];
        const rows = x.length;
        const element = {
          simulation: binding.simulation,
          x: recipe.x === null ? x : bindingValues(recipe.x, curves, state, rows),
          y: bindingValues(recipe.y, curves, state, rows),
          x_unit: recipe.x === null ? run.units?.x ?? null : recipe.x.unit ?? null,
          unit: recipe.y.unit ?? null
        };
        if (recipe.yerr !== null && recipe.yerr !== void 0) element.yerr = bindingValues(recipe.yerr, curves, state, rows);
        elements[binding.element] = element;
      }
      const failed = keys.filter((_, k) => results[k] === null);
      const resolved = stateOf(knobs, values);
      const first = answer.runs[keys[0]];
      const specHash = await sha256Hex(
        canonicalJson({
          contract: LIVE_CONTRACT,
          model,
          figure: id,
          variant,
          declaration: { bindings, simulations: declaration.simulations, axes: knobs },
          model_sha256: Object.fromEntries(keys.map((key) => [key, answer.runs[key].model_sha256])),
          values: resolved,
          engine: ENGINE,
          settings: Object.fromEntries(
            [...new Set(keys.map((key) => answer.runs[key].model))].map((key) => [key, hashedSettings(bundleData, key)])
          )
        })
      );
      return {
        contract: LIVE_CONTRACT,
        spec_hash: specHash,
        elements,
        provenance: provenanceOf(bundleData, model, id, first, started),
        status: { ok: failed.length === 0, simulations: keys.length, failed }
      };
    };
    const populationOf = (bundleData, model, id, variant) => {
      const answer = answersOf(bundleData, model, variant).populations?.[id];
      if (!answer) {
        const within = variant === "" ? "" : ` in its variant '${variant}'`;
        throw new HttpError(404, `'${id}' is no population panel of the model '${model}'${within}.`);
      }
      const declaration = answer.declaration;
      if (declaration?.contract !== POPULATION_CONTRACT) {
        throw new Error(`the population ${id} is declared in the contract ${declaration?.contract}, not ${POPULATION_CONTRACT}`);
      }
      const n = declaration.population?.n;
      const k = (declaration.scan?.values ?? []).length;
      if (!Number.isSafeInteger(n) || n < 1 || n > MAX_DRAWS) {
        throw new Error(`the population ${id} declares ${n} patients, not 1 to ${MAX_DRAWS}`);
      }
      if (n * k > MAX_POPULATION_SIMULATIONS) {
        throw new Error(`the population ${id} declares ${n} patients over ${k} values of its scan, ${n * k} simulations, more than ${MAX_POPULATION_SIMULATIONS}`);
      }
      const rows = answer.run?.scores?.values?.length;
      if (rows !== n) throw new Error(`the run of the population ${id} carries ${rows} rows of scores, not the ${n} patients of its declaration`);
      return answer;
    };
    const simulatePopulation = async (bundleData, pool, model, id, text2, signal, jobs) => {
      const started = globalThis.performance?.now() ?? Date.now();
      const { values, scan, variant } = readPopulationBody(text2);
      const answer = populationOf(bundleData, model, id, variant);
      const { declaration, run } = answer;
      const knobs = declaration.axes ?? [];
      const axis = declaration.scan.knob;
      const { numbers: numbers2, known } = populationState(id, knobs, axis, declaration.scan.values, values, scan);
      if ((run.output ?? "grid") !== "times" || !Array.isArray(run.times)) {
        throw new Error(`the run of the population ${id} outputs ${JSON.stringify(run.output)}, not its times`);
      }
      const info = await abortable(modelOf(bundleData, pool, run.model), signal);
      const base = new Map(preinitOf(run, knobs, numbers2, `the population ${id}`));
      const flags = run.known ?? {};
      for (const knob of Object.keys(known)) {
        if (!Object.hasOwn(flags, knob)) throw new Error(`the run of the population ${id} has no flag of its optional knob ${knob}`);
      }
      for (const [knob, parameter] of Object.entries(flags)) {
        if (typeof known[knob] !== "number") throw new Error(`the run of the population ${id} flags ${knob}, which is no optional knob`);
        base.set(parameter, known[knob]);
      }
      const parameters = run.scores.parameters;
      const changes = changesOf(run, numbers2);
      const seed = runSeed(run, `the population ${id}`);
      checkSeed(info, seed, id);
      const points = run.scores.values.map((row, i) => {
        if (row.length !== parameters.length) throw new Error(`the run of the population ${id} has a row of ${row.length} scores, not ${parameters.length}`);
        const preinit = new Map(base);
        parameters.forEach((parameter, k) => preinit.set(parameter, row[k]));
        return { preinit: [...preinit].sort(([a], [b]) => a < b ? -1 : a > b ? 1 : 0), changes, seed: pointSeed(seed, i) };
      });
      const runKey = JSON.stringify([run.model, run.start, run.end, run.points, outputOf(run), run.steady_state, points]);
      const results = await runs.get(runKey, pointsRunner(pool, info, run, points, jobs), signal);
      const doubled = changeTimes(run);
      const times = run.times.flatMap((time) => doubled.has(time) ? [time, time] : [time]);
      const n = points.length;
      const finite2 = (value) => Number.isFinite(value) ? value : null;
      const scalars = Object.fromEntries(run.scalars.map((spec) => [spec.id, new Array(n).fill(null)]));
      const draws = Object.fromEntries(Object.keys(run.draws).map((name) => [name, new Array(n).fill(null)]));
      const failed = [];
      results.forEach((result, patient) => {
        if (result === null) {
          failed.push(patient);
          return;
        }
        const rows = rowsOfRun(run, result);
        if (rows.length !== times.length) throw new Error(`the run of the population ${id} has ${rows.length} rows, its times ${times.length}`);
        const width = result.columns.length;
        const curves = {};
        for (const [curve, spec] of Object.entries(run.curves ?? {})) {
          if (spec.factor !== 1 || (spec.conversion ?? null) !== null) {
            throw new Error(`the curve ${curve} of the population ${id} is converted, not in the units of the model`);
          }
          const column = result.columns.indexOf(spec.selection);
          if (column < 0) throw new Error(`the model ${run.model} does not select ${spec.selection}`);
          curves[curve] = rows.map((r) => result.values[r * width + column]);
        }
        const drawn = {};
        for (const [name, curve] of Object.entries(run.draws)) {
          if (!curves[curve]) throw new Error(`the run of the population ${id} has no curve ${curve} of the draw ${name}`);
          drawn[name] = curves[curve][0];
          draws[name][patient] = finite2(drawn[name]);
        }
        const derived = {};
        const scope = { state: numbers2, curves, times, known, draws: drawn, scalars: derived };
        for (const spec of run.scalars) {
          const value = evaluate(spec.tree, scope);
          derived[spec.id] = value;
          scalars[spec.id][patient] = finite2(spec.factor !== 1 ? value * spec.factor : value);
        }
      });
      const resolved = {};
      for (const knob of knobs) {
        if (knob.id === axis) continue;
        if (Object.hasOwn(values, knob.id)) resolved[knob.id] = values[knob.id];
        else resolved[knob.id] = knob.optional ? null : knob.default;
      }
      const specHash = await sha256Hex(
        canonicalJson({
          contract: POPULATION_RESULT_CONTRACT,
          model,
          population: id,
          variant,
          declaration,
          model_sha256: run.model_sha256,
          values: resolved,
          scan,
          engine: ENGINE,
          settings: hashedSettings(bundleData, run.model)
        })
      );
      return {
        contract: POPULATION_RESULT_CONTRACT,
        spec_hash: specHash,
        scan,
        scalars,
        draws,
        units: Object.fromEntries(run.scalars.map((spec) => [spec.id, spec.unit ?? null])),
        provenance: provenanceOf(bundleData, model, id, run, started),
        status: { ok: failed.length === 0, patients: n, failed }
      };
    };
    async function endpoint(input, init = {}) {
      const { url, method, headers, signal, body } = await readInput(input, init ?? {});
      signal?.throwIfAborted();
      try {
        const at = url.indexOf("/api/");
        const [path, query = ""] = (at < 0 ? "" : url.slice(at)).split("#")[0].split("?");
        let target;
        try {
          target = route(path);
        } catch {
          target = null;
        }
        if (!target) throw new HttpError(404, "Not Found");
        if (method !== target.method) throw new HttpError(405, "Method Not Allowed", { allow: target.method });
        const { bundle: data, pool } = await abortable(
          loaded().catch((error) => {
            throw new HttpError(500, `The bundle ${bundleUrl} could not be loaded: ${error.message}`);
          }),
          signal
        );
        if (target.model !== data.model) throw new HttpError(404, `'${target.model}' is no model of this service.`);
        const runners = { simulate, mapSimulate: simulateMap, figureSimulate: simulateFigure, populationSimulate: simulatePopulation };
        if (target.name in runners) {
          const deadline = deadlineOf(headers, deadlineMs);
          const jobs = deadline === void 0 ? {} : { deadlineMs: deadline };
          let answer2;
          try {
            answer2 = await runners[target.name](data, pool, target.model, target.panel, body, signal, jobs);
          } catch (error) {
            if (error instanceof HttpError || error === signal?.reason) throw error;
            const what = { simulate: "panel", mapSimulate: "map panel", figureSimulate: "live figure", populationSimulate: "population panel" }[target.name];
            throw new HttpError(500, `The ${what} '${target.panel}' of the model '${target.model}' did not run: ${error.message}`);
          }
          return json(200, answer2);
        }
        const variant = new URLSearchParams(query).get("variant") ?? "";
        if (target.name === "app") {
          const app = answersOf(data, target.model, variant).app;
          if (app === null || app === void 0) throw new HttpError(404, `The model '${target.model}' declares no app.`);
          return json(200, app);
        }
        if (target.name === "population") {
          return json(200, populationOf(data, target.model, target.panel, variant).declaration);
        }
        if (target.name === "map" || target.name === "figure") {
          return json(200, partOf(data, target.model, target.name, target.panel, variant).declaration);
        }
        const answer = panelOf(data, target.model, target.panel, variant);
        return json(200, target.name === "panel" ? answer.declaration : answer.data);
      } catch (error) {
        if (signal?.aborted && error === signal.reason) throw error;
        const failure = error instanceof HttpError ? { status: error.status, detail: error.message, headers: error.headers } : { status: 500, detail: `The endpoint failed: ${error?.message ?? error}`, headers: void 0 };
        if (failure.status >= 500 && onError) onError({ status: failure.status, detail: failure.detail, url });
        return json(failure.status, { detail: failure.detail }, failure.headers);
      }
    }
    endpoint.close = () => {
      closed = true;
      ownPool?.close();
    };
    return endpoint;
  }

  // plot.mjs
  var WASI2 = "wasi_snapshot_preview1";
  var PLOT_EXPORTS = [
    "allocate",
    "deallocate",
    "render",
    "geometry",
    "pick",
    "colors",
    "fitplot",
    "prepare",
    "render_prepared",
    "geometry_prepared",
    "pick_prepared",
    "release",
    "memory"
  ];
  var MAX_DIAGNOSTICS = 4096;
  var PlotError = class extends Error {
    constructor(message) {
      super(message);
      this.name = "PlotError";
    }
  };
  function isNode() {
    return typeof process !== "undefined" && Boolean(process.versions?.node);
  }
  async function bytesOf2(source) {
    if (source instanceof WebAssembly.Module) return source;
    if (source instanceof ArrayBuffer || ArrayBuffer.isView(source)) return source;
    if (!(source instanceof URL) && typeof source !== "string") {
      throw new TypeError("loadPlot takes a URL, a path, an ArrayBuffer, a Uint8Array or a WebAssembly.Module");
    }
    const text2 = String(source);
    const nodeFs = "node:fs/promises";
    const nodeUrl = "node:url";
    if (/^file:/i.test(text2)) {
      if (!isNode()) throw new Error(`plot.wasm: ${text2} is a file URL, which only Node reads`);
      const { fileURLToPath } = await import(nodeUrl);
      return (await import(nodeFs)).readFile(fileURLToPath(text2));
    }
    if (typeof source === "string" && isNode() && !/^[a-z][a-z0-9+.-]*:\/\//i.test(text2)) {
      return (await import(nodeFs)).readFile(source);
    }
    if (typeof source === "string" && !isNode() && !/^[a-z][a-z0-9+.-]*:/i.test(text2)) {
      const base = globalThis.location?.href;
      source = base ? new URL(text2, base) : text2;
    }
    let response;
    try {
      response = await fetch(source);
    } catch (error) {
      throw new Error(`plot.wasm: ${text2} is read as a URL (a browser has no paths): ${error.message}`, {
        cause: error
      });
    }
    if (!response.ok) throw new Error(`plot.wasm: ${response.status} for ${text2}`);
    return response.arrayBuffer();
  }
  var encoder = new TextEncoder();
  var decoder = new TextDecoder("utf-8", { fatal: true });
  function instantiate(module) {
    let memory = null;
    let written = "";
    const imports = {};
    for (const { module: from, name, kind } of WebAssembly.Module.imports(module)) {
      if (from !== WASI2 || kind !== "function") {
        throw new Error(`plot.wasm imports ${from}.${name} (${kind}), which is no function of WASI`);
      }
      imports[name] = () => {
        throw new Error(`plot.wasm called WASI ${name}`);
      };
    }
    imports.random_get = (pointer, length) => {
      const bytes = new Uint8Array(memory.buffer, pointer >>> 0, length >>> 0);
      for (let at = 0; at < bytes.length; at += 65536) {
        globalThis.crypto.getRandomValues(bytes.subarray(at, Math.min(at + 65536, bytes.length)));
      }
      return 0;
    };
    imports.fd_write = (fd, iovs, count, nwritten) => {
      const view = new DataView(memory.buffer);
      let total = 0;
      for (let i = 0; i < count >>> 0; i += 1) {
        const pointer = view.getUint32((iovs >>> 0) + 8 * i, true);
        const length = view.getUint32((iovs >>> 0) + 8 * i + 4, true);
        if (written.length < MAX_DIAGNOSTICS) {
          written += new TextDecoder().decode(new Uint8Array(memory.buffer, pointer, length));
        }
        total += length;
      }
      view.setUint32(nwritten >>> 0, total, true);
      return 0;
    };
    const instance = new WebAssembly.Instance(module, { [WASI2]: imports });
    memory = instance.exports.memory;
    instance.exports._initialize?.();
    return { exports: instance.exports, diagnostics: () => written.trim().slice(0, MAX_DIAGNOSTICS) };
  }
  function columnValues(column) {
    if (Array.isArray(column)) {
      return Float64Array.from(column, (v) => typeof v === "number" && Number.isFinite(v) ? v : NaN);
    }
    const keys = column !== null && typeof column === "object" ? Object.keys(column) : [];
    if (keys.length !== 1 || keys[0] !== "f64" || typeof column.f64 !== "string") {
      throw new PlotError('a column is an array of numbers or {"f64": "<base64>"}');
    }
    let binary;
    try {
      binary = atob(column.f64);
    } catch {
      throw new PlotError("`f64` is no base64 of doubles");
    }
    if (binary.length % 8 !== 0) {
      throw new PlotError(`\`f64\` holds ${binary.length} bytes, which are no whole doubles of 8 bytes`);
    }
    const bytes = new Uint8Array(binary.length);
    for (let i = 0; i < binary.length; i += 1) bytes[i] = binary.charCodeAt(i);
    const view = new DataView(bytes.buffer);
    const values = new Float64Array(binary.length / 8);
    for (let i = 0; i < values.length; i += 1) {
      const v = view.getFloat64(i * 8, true);
      values[i] = Number.isFinite(v) ? v : NaN;
    }
    return values;
  }
  function textOf(spec) {
    const text2 = typeof spec === "string" ? spec : JSON.stringify(spec);
    if (typeof text2 !== "string") throw new TypeError("the spec is not JSON");
    return text2;
  }
  function plainValue(_key, value) {
    if (ArrayBuffer.isView(value) && !(value instanceof DataView)) return Array.from(value, plainNumber);
    return typeof value === "number" ? plainNumber(value) : value;
  }
  function plainNumber(value) {
    if (typeof value !== "number" || Number.isFinite(value)) return value;
    if (Number.isNaN(value)) return null;
    return value > 0 ? "Infinity" : "-Infinity";
  }
  var Plot = class {
    #exports;
    #diagnostics;
    #failure = null;
    /**
     * @param {object} exports the exports of an instance of `plot.wasm`
     * @param {() => string} [diagnostics] what the instance wrote, for the message of a failure
     */
    constructor(exports, diagnostics = () => "") {
      this.#exports = exports;
      this.#diagnostics = diagnostics;
    }
    /** The exports of the instance, for the prepared figures of this plot. */
    get _exports() {
      return this.#exports;
    }
    /** Whether an earlier call failed and this instance is unusable. */
    get broken() {
      return this.#failure !== null;
    }
    /** Throws when an earlier call failed. */
    #check() {
      if (this.#failure) {
        throw new Error(`plot.wasm failed in an earlier call (${this.#failure}); the instance is unusable, load a new Plot`);
      }
    }
    /** Marks the instance broken by an exception which is no refusal of a spec, before any free. */
    #note(error) {
      if (!(error instanceof PlotError)) this.#failure ??= error?.message ?? String(error);
    }
    /** Frees buffers, a failing free marks the instance broken. */
    #free(buffers) {
      if (this.#failure) return;
      try {
        for (const [pointer, length] of buffers) this.#exports.deallocate(pointer, length);
      } catch (error) {
        this.#failure = error.message;
      }
    }
    /**
     * Runs `body` on the instance: any exception but a `PlotError` marks it broken.
     *
     * @template T
     * @param {() => T} body the calls into the instance
     * @returns {T} its result
     */
    #guard(body) {
      this.#check();
      try {
        return body();
      } catch (error) {
        if (error instanceof PlotError) throw error;
        this.#note(error);
        const wrote = this.#diagnostics();
        throw new Error(
          `plot.wasm failed (${this.#failure})${wrote ? `: ${wrote}` : ""}; the instance is unusable, load a new Plot`,
          { cause: error }
        );
      }
    }
    /** The text at the two words of `out`, freed; a `PlotError` of it when `status` is not 1. */
    #take(out, status) {
      const exports = this.#exports;
      const words = new DataView(exports.memory.buffer, out, 8);
      const pointer = words.getUint32(0, true);
      const length = words.getUint32(4, true);
      let text2;
      try {
        text2 = decoder.decode(new Uint8Array(exports.memory.buffer, pointer, length));
      } finally {
        this.#free([[pointer, length]]);
      }
      if (status !== 1) throw new PlotError(text2);
      return text2;
    }
    /** Calls `invoke(pointer, length, out)` on the text of a spec and gives the text it answers. */
    #call(spec, invoke) {
      const input = encoder.encode(textOf(spec));
      return this.#guard(() => {
        const exports = this.#exports;
        let pointer = 0;
        let out = 0;
        try {
          pointer = exports.allocate(input.length) >>> 0;
          new Uint8Array(exports.memory.buffer, pointer, input.length).set(input);
          out = exports.allocate(8) >>> 0;
          return this.#take(out, invoke(pointer, input.length, out));
        } catch (error) {
          this.#note(error);
          throw error;
        } finally {
          this.#free([
            [out, 8],
            [pointer, input.length]
          ]);
        }
      });
    }
    /** Calls `invoke(out)` of a prepared figure and gives the text it answers. */
    _callPrepared(invoke) {
      return this.#guard(() => {
        const exports = this.#exports;
        let out = 0;
        try {
          out = exports.allocate(8) >>> 0;
          return this.#take(out, invoke(out));
        } catch (error) {
          this.#note(error);
          throw error;
        } finally {
          this.#free([[out, 8]]);
        }
      });
    }
    /** Releases a handle; nothing for an instance which failed, whose memory is gone with it. */
    _release(handle) {
      if (this.#failure) return;
      this.#guard(() => this.#exports.release(handle));
    }
    /**
     * The SVG of a figure, the bytes of the renderer of the python package.
     *
     * @param {object|string} spec a `figure/1` spec, an object or its JSON text
     * @returns {string} the SVG
     * @throws {PlotError} with `path: what is wrong` for a spec which is refused
     */
    render(spec) {
      return this.#call(spec, (p, n, out) => this.#exports.render(p, n, out));
    }
    /**
     * The geometry of a figure in its pixels: the `width` and `height` it is drawn at (the size of
     * the spec grown by the legends outside the plots, the size of the SVG), its `plots`, their
     * scales and the `legend_entries`.
     *
     * @param {object|string} spec a `figure/1` spec
     * @returns {object} the geometry
     * @throws {PlotError} for a spec which is refused
     */
    geometry(spec) {
      return JSON.parse(this.#call(spec, (p, n, out) => this.#exports.geometry(p, n, out)));
    }
    /**
     * The data point nearest to the pixel `(x, y)` of the figure within `radius` pixels. It parses
     * the spec and plans the layout on every call; a figure which is asked often is `prepare`d.
     *
     * @param {object|string} spec a `figure/1` spec
     * @param {number} x the pixel from the left
     * @param {number} y the pixel from the top
     * @param {number} [radius=8] the reach in pixels
     * @returns {object|null} the point in data units, or `null` when there is none
     * @throws {PlotError} for a spec which is refused
     */
    pick(spec, x, y, radius = 8) {
      return JSON.parse(this.#call(spec, (p, n, out) => this.#exports.pick(p, n, x, y, radius, out)));
    }
    /**
     * The colours `#rrggbb` the renderer fills the polygons of a `polygons` element with, one per
     * value: the colour of the value on the scale, `missing` for a value without one (`null`, not
     * finite, not positive on a log scale). A page recolours a drawn figure with them.
     *
     * @param {{scale: object, values: Array<number|null>, missing?: string}} request the
     *   `scale`, the `values` and the `missing` colour of the element
     * @returns {string[]} the colours
     * @throws {PlotError} with `path: what is wrong` for a request which is refused
     */
    colors(request) {
      return JSON.parse(this.#call(request, (p, n, out) => this.#exports.colors(p, n, out)));
    }
    /**
     * The `figure/1` spec of a plot of a fit, built by `sbmlsim-fitplots` in the module: the spec
     * the python package builds (`sbmlsim_core.fitplots`), which `render` draws. The input is the
     * one of the plot (see `docs/fitplots.md`); typed arrays and numbers which are not finite are
     * read as such, a `NaN` as no value.
     *
     * @param {string} name the plot, a key of `FIT_PLOTS` (`"waterfall"`, `"goodness_of_fit"`, ...)
     * @param {object} input the input of the plot
     * @returns {object} the spec
     * @throws {PlotError} with what is wrong for a plot which is not known or an input which is
     *   refused
     */
    fitPlot(name, input) {
      const request = JSON.stringify({ plot: name, input }, plainValue);
      return JSON.parse(this.#call(request, (p, n, out) => this.#exports.fitplot(p, n, out)));
    }
    /**
     * Parses a spec and plans its layout once, for the many answers of a pointer moving over it.
     *
     * @param {object|string} spec a `figure/1` spec
     * @returns {PreparedFigure} the figure, which holds memory of the module until it is disposed
     * @throws {PlotError} for a spec which is refused
     */
    prepare(spec) {
      const input = encoder.encode(textOf(spec));
      const handle = this.#guard(() => {
        const exports = this.#exports;
        let pointer = 0;
        let out = 0;
        try {
          pointer = exports.allocate(input.length) >>> 0;
          new Uint8Array(exports.memory.buffer, pointer, input.length).set(input);
          out = exports.allocate(8) >>> 0;
          const handle2 = exports.prepare(pointer, input.length, out);
          if (handle2 === 0) this.#take(out, 0);
          return handle2;
        } catch (error) {
          this.#note(error);
          throw error;
        } finally {
          this.#free([
            [out, 8],
            [pointer, input.length]
          ]);
        }
      });
      return new PreparedFigure(this, handle);
    }
  };
  var REGISTRY = new FinalizationRegistry(({ plot, handle }) => {
    try {
      plot._release(handle);
    } catch {
    }
  });
  var FIT_PLOTS = Object.freeze({
    waterfall: "waterfall",
    traces: "traces",
    goodness_of_fit: "goodnessOfFit",
    bland_altman: "blandAltman",
    residual_boxplot: "residualBoxplot",
    cost_bar: "costBar",
    parameters: "parameters",
    observables: "observables",
    prediction_bands: "predictionBands",
    profiles: "profiles",
    correlation: "correlation",
    sensitivity: "sensitivity",
    sensitivity_matrix: "sensitivityMatrix",
    chains: "chains",
    marginals: "marginals",
    pairs: "pairs"
  });
  function createFitPlots({ plot } = {}) {
    if (!(plot instanceof Plot)) throw new TypeError("createFitPlots needs the Plot of loadPlot");
    return Object.freeze(
      Object.fromEntries(
        Object.entries(FIT_PLOTS).map(([name, method]) => [method, (input) => plot.fitPlot(name, input)])
      )
    );
  }
  var PreparedFigure = class {
    #plot;
    #handle;
    #exports;
    /**
     * @param {Plot} plot the plot which prepared it
     * @param {number} handle the handle of the module
     */
    constructor(plot, handle) {
      this.#plot = plot;
      this.#handle = handle;
      this.#exports = plot._exports;
      REGISTRY.register(this, { plot, handle }, this);
    }
    /** The handle, or a throw for a disposed figure. */
    #live() {
      if (this.#handle === 0) throw new Error("the prepared figure is disposed");
      return this.#handle;
    }
    /**
     * The SVG of the figure.
     *
     * @returns {string} the SVG, the bytes of `Plot.render` of its spec
     */
    svg() {
      const handle = this.#live();
      return this.#plot._callPrepared((out) => this.#exports.render_prepared(handle, out));
    }
    /**
     * The geometry of the figure in its pixels.
     *
     * @returns {object} as `Plot.geometry`
     */
    geometry() {
      const handle = this.#live();
      return JSON.parse(this.#plot._callPrepared((out) => this.#exports.geometry_prepared(handle, out)));
    }
    /**
     * The data point nearest to the pixel `(x, y)` within `radius` pixels.
     *
     * @param {number} x the pixel from the left
     * @param {number} y the pixel from the top
     * @param {number} [radius=8] the reach in pixels
     * @returns {object|null} as `Plot.pick`
     */
    pick(x, y, radius = 8) {
      const handle = this.#live();
      return JSON.parse(this.#plot._callPrepared((out) => this.#exports.pick_prepared(handle, x, y, radius, out)));
    }
    /** Frees the figure in the module (a figure dropped without it is freed when it is garbage collected, at a time nobody decides); a disposed figure throws when it is used, and disposing it again does nothing. */
    dispose() {
      if (this.#handle === 0) return;
      const handle = this.#handle;
      this.#handle = 0;
      REGISTRY.unregister(this);
      this.#plot._release(handle);
    }
  };
  async function loadPlot(source) {
    const bytes = await bytesOf2(source);
    const module = bytes instanceof WebAssembly.Module ? bytes : await WebAssembly.compile(bytes);
    const exports = new Set(WebAssembly.Module.exports(module).map((entry) => entry.name));
    const missing = PLOT_EXPORTS.filter((name) => !exports.has(name));
    if (missing.length > 0) throw new Error(`plot.wasm does not export ${missing.join(", ")}`);
    const { exports: instance, diagnostics } = instantiate(module);
    return new Plot(instance, diagnostics);
  }

  // figure.mjs
  var STYLE_ID = "sbmlsim-figure-style";
  var HIDDEN = "sbmlsim-hidden";
  var SELECTED = "sbmlsim-selected";
  var DIMMED = "sbmlsim-dimmed";
  var TOOLTIP = "sbmlsim-tooltip";
  var STYLE = [
    `.${HIDDEN}{display:none}`,
    `.${DIMMED}{opacity:.25}`,
    ".sbmlsim-legend-entry[role=button]{cursor:pointer}",
    '.sbmlsim-legend-entry[aria-pressed="false"]{opacity:.4}',
    ".sbmlsim-legend-entry[role=button]:focus{outline:none}",
    ".sbmlsim-legend-entry[role=button]:focus-visible{outline:2px solid #0969da;outline-offset:1px}",
    "[data-polygon][role=button]{cursor:pointer}",
    "[data-polygon][role=button]:focus{outline:none}",
    // the outline of the box of a polygon would frame its neighbours too: its own edge is drawn
    "[data-polygon][role=button]:focus-visible{stroke:#0969da;stroke-width:2.5px;stroke-linejoin:round}",
    `.${TOOLTIP}{position:absolute;z-index:10;pointer-events:none;max-width:24em;padding:4px 8px;background:#ffffff;color:#1b1f24;border:1px solid #d0d7de;border-radius:4px;box-shadow:0 1px 4px rgba(27,31,36,.15);font:12px/1.4 Inter,-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Helvetica,Arial,sans-serif;font-variant-numeric:tabular-nums;white-space:nowrap}`,
    `.${TOOLTIP}[hidden]{display:none}`,
    `.${TOOLTIP}-label{font-weight:600}`,
    `.${TOOLTIP}-name{color:#57606a}`
  ].join("\n");
  var PICK_EVENT = "sbmlsim-pick";
  var RECOLOURED = /* @__PURE__ */ new Set(["values", "scale"]);
  function sameJson(a, b) {
    if (a === b) return true;
    if (typeof a === "number" && typeof b === "number") return Number.isNaN(a) && Number.isNaN(b);
    if (typeof a !== "object" || typeof b !== "object" || a === null || b === null) return false;
    if (Array.isArray(a) || Array.isArray(b)) {
      if (!Array.isArray(a) || !Array.isArray(b) || a.length !== b.length) return false;
      for (let i = 0; i < a.length; i += 1) if (!sameJson(a[i], b[i])) return false;
      return true;
    }
    const keys = Object.keys(a);
    if (keys.length !== Object.keys(b).length) return false;
    return keys.every((key) => Object.hasOwn(b, key) && sameJson(a[key], b[key]));
  }
  function sameBut(a, b, skip) {
    const keys = (object) => Object.keys(object).filter((key) => !skip.has(key));
    const ka = keys(a);
    if (ka.length !== keys(b).length) return false;
    return ka.every((key) => Object.hasOwn(b, key) && sameJson(a[key], b[key]));
  }
  function valueCount(column) {
    try {
      return columnValues(column).length;
    } catch {
      return void 0;
    }
  }
  function recolouredElements(current, next) {
    const plots = /* @__PURE__ */ new Set(["plots"]);
    const elements = /* @__PURE__ */ new Set(["elements"]);
    if (!Array.isArray(current?.plots) || !Array.isArray(next?.plots)) return null;
    if (!sameBut(current, next, plots) || current.plots.length !== next.plots.length) return null;
    const changed = [];
    for (let p = 0; p < next.plots.length; p += 1) {
      const [a, b] = [current.plots[p], next.plots[p]];
      if (!sameBut(a, b, elements)) return null;
      const [ea, eb] = [a.elements ?? [], b.elements ?? []];
      if (ea.length !== eb.length) return null;
      for (let e = 0; e < eb.length; e += 1) {
        const [x, y] = [ea[e], eb[e]];
        if (x?.kind === "polygons" && y?.kind === "polygons") {
          if (!sameBut(x, y, RECOLOURED) || valueCount(y.values) !== y.rings?.length) return null;
          if (!sameJson(x.values, y.values) || !sameJson(x.scale, y.scale)) changed.push([x, y]);
        } else if (!sameJson(x, y)) {
          return null;
        }
      }
    }
    return changed;
  }
  var OFFSET = 12;
  var RADIUS = 8;
  function formatValue(value, unit) {
    let text2;
    if (!Number.isFinite(value) || value === 0) {
      text2 = String(value);
    } else {
      const magnitude = Math.abs(value);
      text2 = magnitude >= 1e-3 && magnitude < 1e5 ? String(Number(value.toPrecision(4))) : value.toExponential(3).replace(/\.?0+e/, "e");
    }
    return unit ? `${text2} ${unit}` : text2;
  }
  function groupOf(element) {
    if (typeof element.legend === "string") return element.legend;
    return typeof element.label === "string" ? element.id : null;
  }
  function oneLine(text2) {
    return String(text2).replace(/\s*\n\s*/g, " ");
  }
  function injectStyle(document) {
    if (document.getElementById(STYLE_ID)) return;
    const style = document.createElement("style");
    style.id = STYLE_ID;
    style.textContent = STYLE;
    (document.head ?? document.documentElement).append(style);
  }
  function svgChild(container) {
    for (const child of container.children) {
      if (child.localName?.toLowerCase() === "svg" || child.tagName?.toLowerCase() === "svg") return child;
    }
    return container.querySelector?.("svg") ?? null;
  }
  function parseSvg(document, text2) {
    const holder = document.createElement("div");
    holder.innerHTML = text2;
    const svg = holder.querySelector("svg");
    if (!svg) throw new Error("the renderer gave no SVG");
    return svg;
  }
  function sameScale(a, b) {
    if (!a || !b) return !a && !b;
    const close = (u, v) => Math.abs(u - v) <= 1e-9 * Math.max(1, Math.abs(u), Math.abs(v));
    return a.kind === b.kind && a.reverse === b.reverse && close(a.low, b.low) && close(a.high, b.high);
  }
  function implicitCategories(plot, name) {
    const heatmap = plot.elements.find((element) => element.kind === "heatmap" && element.axis !== "y2");
    if (!heatmap) return null;
    if (name === "x") return heatmap.x_edges ? null : heatmap.columns;
    if (name === "y") return heatmap.y_edges ? null : heatmap.rows;
    return null;
  }
  function filteredSpec(spec, geometry, keep, only) {
    const scales = new Map(geometry.plots.map((plot) => [plot.id, plot]));
    return {
      ...spec,
      plots: spec.plots.map((plot) => {
        const drawn = scales.get(plot.id);
        const elements = plot.id === only ? plot.elements.filter(keep) : [];
        const out = { ...plot, legend: false, elements };
        delete out.legend_swatches;
        delete out.legend_order;
        delete out.declared_legends;
        for (const name of ["x", "y", "y2"]) {
          const scale = drawn?.[name];
          if (!plot[name] || !scale) continue;
          if (scale.kind === "category") {
            if (plot[name].scale === "category") continue;
            const categories = implicitCategories(plot, name);
            if (categories) out[name] = { ...plot[name], scale: "category", categories, reverse: scale.reverse };
            continue;
          }
          const axis = { ...plot[name], min: scale.low, max: scale.high };
          delete axis.frame;
          out[name] = axis;
        }
        return out;
      })
    };
  }
  function sameLayout(drawn, filtered, id) {
    const plot = drawn.plots.find((candidate) => candidate.id === id);
    const other = filtered.plots.find((candidate) => candidate.id === id);
    return plot !== void 0 && other !== void 0 && Math.abs(other.rect.width - plot.rect.width) < 1e-6 && Math.abs(other.rect.height - plot.rect.height) < 1e-6 && sameScale(plot.x, other.x) && sameScale(plot.y, other.y) && sameScale(plot.y2, other.y2);
  }
  function plotsAt(geometry, x, y, radius) {
    const inside = (rect, grow) => x >= rect.x - grow && x <= rect.x + rect.width + grow && y >= rect.y - grow && y <= rect.y + rect.height + grow;
    const holding = geometry.plots.filter((plot) => inside(plot.rect, 0));
    const near = geometry.plots.filter((plot) => !inside(plot.rect, 0) && inside(plot.rect, radius));
    return [...holding, ...near];
  }
  function readoutLines(hit, plot, element, format) {
    const values = hit.values ?? {};
    const xAxis = plot.x ?? {};
    const yAxis = (element.axis === "y2" ? plot.y2 : plot.y) ?? {};
    const name = (axis, fallback) => axis.label ? oneLine(axis.label) : fallback;
    const at = (axis, value) => {
      if (axis.scale === "category" && Number.isInteger(value) && axis.categories?.[value] !== void 0) {
        return axis.categories[value];
      }
      return format(value, axis.unit);
    };
    const plusMinus = (axis, value, error) => error === void 0 || error === null ? at(axis, value) : `${format(value)} ± ${format(error, axis.unit)}`;
    const has = (key) => typeof values[key] === "number";
    const lines = [];
    switch (element.kind) {
      case "curve":
        lines.push([name(xAxis, "x"), plusMinus(xAxis, values.x, values.xerr)]);
        lines.push([name(yAxis, "y"), plusMinus(yAxis, values.y, values.yerr)]);
        break;
      case "text":
        lines.push([name(xAxis, "x"), at(xAxis, values.x)], [name(yAxis, "y"), at(yAxis, values.y)]);
        break;
      case "band":
        lines.push([name(xAxis, "x"), at(xAxis, values.x)]);
        if (has("median")) lines.push(["median", format(values.median, yAxis.unit)]);
        lines.push(["low", format(values.low, yAxis.unit)], ["high", format(values.high, yAxis.unit)]);
        break;
      case "area":
        lines.push([name(xAxis, "x"), at(xAxis, values.x)]);
        lines.push(["from", format(values.from, yAxis.unit)], ["to", format(values.to, yAxis.unit)]);
        break;
      case "bar": {
        const [position, length] = element.horizontal ? [yAxis, xAxis] : [xAxis, yAxis];
        lines.push([name(position, "position"), at(position, values.x)]);
        lines.push([name(length, "value"), plusMinus(length, values.height, values.err)]);
        break;
      }
      case "box":
        lines.push([name(xAxis, "x"), at(xAxis, values.x)]);
        for (const [key, label] of [
          ["high_whisker", "high whisker"],
          ["q3", "q3"],
          ["median", "median"],
          ["q1", "q1"],
          ["low_whisker", "low whisker"]
        ]) {
          if (has(key)) lines.push([label, format(values[key], yAxis.unit)]);
        }
        break;
      case "violin":
        lines.push([name(xAxis, "x"), at(xAxis, values.x)]);
        break;
      case "histogram":
        lines.push([name(xAxis, "bin"), `${format(values.low)} to ${format(values.high, xAxis.unit)}`]);
        lines.push(["count", format(values.count)]);
        break;
      case "heatmap":
        {
          if (has("x_low")) lines.push([name(xAxis, "x"), `${format(values.x_low)} to ${format(values.x_high, xAxis.unit)}`]);
          if (has("y_low")) lines.push([name(yAxis, "y"), `${format(values.y_low)} to ${format(values.y_high, yAxis.unit)}`]);
          const bar = plot.colorbar ?? plot.colorbars?.[0];
          const label = bar?.label ? oneLine(bar.label) : "value";
          lines.push([label, format(values.value)]);
        }
        break;
      case "polygons": {
        const value = element.values === void 0 ? void 0 : columnValues(element.values)[hit.index];
        const bar = plot.colorbar ?? plot.colorbars?.[0];
        const label = bar?.label ? oneLine(bar.label) : "value";
        lines.push([label, typeof value === "number" && Number.isFinite(value) ? format(value) : "no value"]);
        break;
      }
      case "rule": {
        const axis = element.orientation === "vertical" ? xAxis : yAxis;
        lines.push([name(axis, "value"), format(values.value, axis.unit)]);
        break;
      }
      default:
        for (const [key, value] of Object.entries(values)) lines.push([key, format(value)]);
    }
    return lines;
  }
  var FigureHandle = class {
    #container;
    #plot;
    #options;
    #document;
    #spec = null;
    #elements = /* @__PURE__ */ new Map();
    #groups = /* @__PURE__ */ new Set();
    #figure = null;
    #geometry = null;
    #svg = null;
    #pickers = /* @__PURE__ */ new Map();
    #hidden = /* @__PURE__ */ new Set();
    #selected = null;
    #tooltip = null;
    #shown = null;
    #lastReadout = null;
    #listeners = [];
    #position = null;
    #role = null;
    #pointerInside = false;
    #pending = null;
    #frame = null;
    #idle = null;
    #disposed = false;
    /**
     * @param {Element} container the element the figure is drawn into
     * @param {import("./plot.mjs").Plot} plot the renderer
     * @param {object|string} spec a `figure/1` spec
     * @param {object} options see `attachFigure`
     */
    constructor(container, plot, spec, options) {
      this.#container = container;
      this.#plot = plot;
      this.#options = {
        readout: options.readout ?? true,
        select: options.select ?? true,
        toggle: options.toggle ?? true,
        format: options.format ?? formatValue
      };
      this.#document = container.ownerDocument;
      injectStyle(this.#document);
      this.#render(spec);
      this.#listen();
    }
    /**
     * Draws a new spec into the container, keeping the hidden and the selected groups by their
     * legend id (a group the new spec lacks is dropped). A spec which differs from the drawn one
     * only in the `values` or the `scale` of `polygons` elements recolours their polygons in
     * place, without a new layout, as a map does in play mode.
     *
     * @param {object|string} spec a `figure/1` spec
     * @throws {PlotError} for a spec which is refused, which leaves the figure as it was
     */
    update(spec) {
      if (this.#disposed) throw new Error("the figure is disposed");
      const parsed = typeof spec === "string" ? JSON.parse(spec) : spec;
      if (this.#recolour(parsed)) return;
      this.#render(parsed);
    }
    /**
     * Recolours the polygons of `next` in place when it differs from the drawn spec only in the
     * `values` or the `scale` of `polygons` elements; false when it differs otherwise, or the
     * renderer refuses a new scale (the spec is then drawn again, which reports it).
     */
    #recolour(next) {
      if (!this.#svg || !this.#spec) return false;
      const changed = recolouredElements(this.#spec, next);
      if (changed === null) return false;
      let fills;
      try {
        fills = changed.map(
          ([, element]) => this.#plot.colors({ scale: element.scale, values: element.values, ...element.missing ? { missing: element.missing } : {} })
        );
      } catch {
        return false;
      }
      const groups = /* @__PURE__ */ new Map();
      for (const node of this.#svg.querySelectorAll(".sbmlsim-polygons[data-element]")) {
        groups.set(node.getAttribute("data-element"), node);
      }
      changed.forEach(([drawn, element], k) => {
        drawn.values = structuredClone(element.values);
        drawn.scale = structuredClone(element.scale);
        const own = !element.stroke && (element.stroke_width ?? 0) > 0;
        for (const path of groups.get(element.id)?.querySelectorAll("[data-index]") ?? []) {
          const fill = fills[k][Number(path.getAttribute("data-index"))];
          if (fill === void 0) continue;
          path.setAttribute("fill", fill);
          if (own) path.setAttribute("stroke", fill);
        }
      });
      if (this.#tooltip && !this.#tooltip.hidden && this.#lastReadout) {
        const { point, at } = this.#lastReadout;
        this.#shown = null;
        this.#readout(point, at, false);
      }
      return true;
    }
    /**
     * The hidden legend groups.
     *
     * @returns {string[]} their ids, sorted
     */
    hidden() {
      return [...this.#hidden].sort();
    }
    /**
     * The selected legend group.
     *
     * @returns {string|null} its id, or `null` without a selection
     */
    selected() {
      return this.#selected;
    }
    /**
     * Removes the listeners and the tooltip, cancels a pending read-out, frees the prepared
     * figures and leaves the static figure: every element shown, nothing selected and the legend
     * entries no buttons. Disposing again does nothing.
     */
    dispose() {
      if (this.#disposed) return;
      this.#disposed = true;
      for (const [target, type, listener] of this.#listeners) target.removeEventListener(type, listener);
      this.#listeners = [];
      this.#cancelFrame();
      this.#cancelIdle();
      this.#tooltip?.remove();
      this.#tooltip = null;
      this.#hidden.clear();
      this.#selected = null;
      this.#apply();
      for (const entry of this.#entries()) {
        for (const name of ["tabindex", "role", "aria-pressed"]) entry.removeAttribute(name);
      }
      this.#pickable(false);
      if (this.#options.toggle && this.#svg) {
        if (this.#role === null) this.#svg.removeAttribute("role");
        else this.#svg.setAttribute("role", this.#role);
      }
      this.#releasePickers();
      this.#figure?.dispose();
      this.#figure = null;
      if (this.#position !== null) this.#container.style.position = this.#position;
    }
    /** Prepares and draws `spec`, keeping the state of the groups it still has. */
    #render(spec) {
      const parsed = structuredClone(typeof spec === "string" ? JSON.parse(spec) : spec);
      const figure = this.#plot.prepare(parsed);
      let svg;
      let geometry;
      try {
        geometry = figure.geometry();
        svg = parseSvg(this.#document, figure.svg());
      } catch (error) {
        figure.dispose();
        throw error;
      }
      this.#cancelFrame();
      this.#releasePickers();
      this.#figure?.dispose();
      this.#figure = figure;
      this.#geometry = geometry;
      this.#spec = parsed;
      this.#elements = /* @__PURE__ */ new Map();
      this.#groups = /* @__PURE__ */ new Set();
      for (const plot of parsed.plots ?? []) {
        for (const element of plot.elements ?? []) {
          this.#elements.set(element.id, { plot, element });
          const group = groupOf(element);
          if (group !== null) this.#groups.add(group);
        }
      }
      for (const group of [...this.#hidden]) if (!this.#groups.has(group)) this.#hidden.delete(group);
      if (this.#selected !== null && (!this.#groups.has(this.#selected) || this.#hidden.has(this.#selected))) {
        this.#selected = null;
      }
      const old = this.#svg ?? svgChild(this.#container);
      if (old?.parentNode && this.#container.contains(old)) old.parentNode.replaceChild(svg, old);
      else this.#container.prepend(svg);
      this.#svg = svg;
      if (this.#options.toggle) {
        this.#role = svg.getAttribute("role");
        svg.setAttribute("role", "figure");
        for (const entry of this.#entries()) {
          entry.setAttribute("tabindex", "0");
          entry.setAttribute("role", "button");
        }
      }
      this.#pickable(true);
      this.#apply();
      this.#hideTooltip();
      this.#prefetch();
    }
    /**
     * The polygons of the pickable `polygons` elements of the drawn figure: `[path, element]`
     * pairs, in the order of the elements and of their polygons.
     */
    #polygons() {
      if (!this.#svg) return [];
      const out = [];
      for (const node of this.#svg.querySelectorAll(".sbmlsim-polygons[data-element]")) {
        const element = this.#elements.get(node.getAttribute("data-element"))?.element;
        if (element?.kind !== "polygons" || !element.pickable) continue;
        for (const path of node.querySelectorAll("[data-polygon]")) out.push([path, element]);
      }
      return out;
    }
    /** Makes the polygons of the pickable elements buttons (`on`), or plain paths again. */
    #pickable(on) {
      for (const [path] of this.#polygons()) {
        if (on) {
          path.setAttribute("tabindex", "0");
          path.setAttribute("role", "button");
          path.setAttribute("aria-label", path.getAttribute("data-polygon"));
        } else {
          for (const name of ["tabindex", "role", "aria-label"]) path.removeAttribute(name);
        }
      }
    }
    /** The polygon of a pickable element an event is on, `null` when it is on none. */
    #polygonOf(event) {
      const path = event.target?.closest?.("[data-polygon]");
      if (!path || !this.#svg?.contains(path)) return null;
      const id = path.closest("[data-element]")?.getAttribute("data-element");
      const element = this.#elements.get(id)?.element;
      if (element?.kind !== "polygons" || !element.pickable) return null;
      return { element: id, polygon: path.getAttribute("data-polygon"), index: Number(path.getAttribute("data-index")) };
    }
    /** Dispatches the pick of a polygon on the container. */
    #pickPolygon(detail) {
      const Event = this.#document.defaultView?.CustomEvent ?? globalThis.CustomEvent;
      this.#container.dispatchEvent(new Event(PICK_EVENT, { detail, bubbles: true }));
    }
    /** The legend entries of the drawn figure. */
    #entries() {
      return this.#svg ? [...this.#svg.querySelectorAll(".sbmlsim-legend-entry[data-legend]")] : [];
    }
    /** Sets the classes of the elements and the pressed state of the entries from the state. */
    #apply() {
      if (!this.#svg) return;
      for (const node of this.#svg.querySelectorAll("[data-element]:not(.sbmlsim-group)")) {
        const group = node.getAttribute("data-legend");
        const hidden = group !== null && this.#hidden.has(group);
        const selected = this.#selected !== null && group === this.#selected;
        node.classList.toggle(HIDDEN, hidden);
        node.classList.toggle(SELECTED, selected);
        node.classList.toggle(DIMMED, this.#selected !== null && !selected);
      }
      if (!this.#options.toggle || this.#disposed) return;
      for (const entry of this.#entries()) {
        entry.setAttribute("aria-pressed", String(!this.#hidden.has(entry.getAttribute("data-legend"))));
      }
    }
    /** Registers a listener which `dispose` removes. */
    #on(target, type, listener) {
      target.addEventListener(type, listener);
      this.#listeners.push([target, type, listener]);
    }
    /** Wires the events of the container and the Escape of the document. */
    #listen() {
      const { toggle, select, readout } = this.#options;
      this.#on(this.#container, "click", (event) => this.#click(event));
      this.#on(this.#container, "keydown", (event) => this.#key(event));
      if (select) this.#on(this.#document, "keydown", (event) => this.#escape(event));
      if (readout || select) {
        this.#on(this.#container, "pointermove", (event) => this.#move(event));
        this.#on(this.#container, "pointerleave", () => this.#leave());
      }
    }
    /** The legend entry `event` is on, `null` when it is on none of the drawn figure. */
    #entryOf(event) {
      const entry = event.target?.closest?.(".sbmlsim-legend-entry[data-legend]");
      return entry && this.#svg?.contains(entry) ? entry : null;
    }
    /**
     * A click: a legend entry toggles its group, a data point (or, between the points, an element
     * of the SVG) selects its group, and the read-out of the point is announced.
     */
    #click(event) {
      const polygon = this.#polygonOf(event);
      if (polygon) {
        this.#pickPolygon(polygon);
        this.#pointerInside = true;
        this.#cancelFrame();
        if (this.#options.readout) this.#readout(this.#point(event), event, true);
        return;
      }
      const entry = this.#entryOf(event);
      if (entry) {
        if (this.#options.toggle) this.#toggle(entry.getAttribute("data-legend"));
        return;
      }
      if (!this.#options.select || !this.#svg?.contains(event.target)) return;
      this.#pointerInside = true;
      this.#cancelFrame();
      const point = this.#point(event);
      const hit = this.#pick(point, "visible");
      let group = hit?.legend ?? null;
      if (group === null) {
        const node = event.target.closest?.("[data-element]");
        const drawn = node && this.#svg.contains(node) ? node.getAttribute("data-legend") : null;
        if (drawn !== null && !this.#hidden.has(drawn)) group = drawn;
      }
      if (group === null) return;
      this.#select(group === this.#selected ? null : group);
      if (this.#options.readout && hit) this.#readout(point, event, true);
    }
    /**
     * Enter or Space on a legend entry toggles its group; Shift+Enter selects it (showing it when
     * it is hidden) or clears the selection when it is selected.
     */
    #key(event) {
      if (event.key !== "Enter" && event.key !== " " && event.key !== "Spacebar") return;
      const polygon = this.#polygonOf(event);
      if (polygon) {
        event.preventDefault();
        this.#pickPolygon(polygon);
        return;
      }
      const entry = this.#options.toggle ? this.#entryOf(event) : null;
      if (!entry) return;
      event.preventDefault();
      const group = entry.getAttribute("data-legend");
      if (event.key === "Enter" && event.shiftKey) {
        if (!this.#options.select) return;
        if (this.#hidden.delete(group)) this.#releasePickers();
        this.#select(group === this.#selected ? null : group);
        return;
      }
      this.#toggle(group);
    }
    /**
     * Escape clears the selection of this figure when the key is pressed inside its container
     * (the focus is in it) or the pointer was last in it, so other figures keep theirs.
     */
    #escape(event) {
      if (event.key !== "Escape" || this.#selected === null) return;
      if (!this.#pointerInside && !this.#container.contains(event.target)) return;
      this.#select(null);
    }
    /** Hides or shows a legend group; hiding the selected group clears the selection. */
    #toggle(group) {
      if (this.#hidden.has(group)) this.#hidden.delete(group);
      else this.#hidden.add(group);
      if (this.#hidden.has(this.#selected)) this.#selected = null;
      this.#releasePickers();
      this.#apply();
      this.#hideTooltip();
      this.#prefetch();
    }
    /** Selects a legend group, `null` clears the selection. */
    #select(group) {
      this.#selected = group;
      this.#releasePickers();
      this.#apply();
      this.#prefetch();
    }
    /** The pixel of the figure under a pointer, the SVG possibly scaled by CSS. */
    #point({ clientX, clientY }) {
      const rect = this.#svg.getBoundingClientRect?.() ?? { left: 0, top: 0, width: 0, height: 0 };
      const sx = rect.width > 0 ? this.#geometry.width / rect.width : 1;
      const sy = rect.height > 0 ? this.#geometry.height / rect.height : 1;
      return { x: (clientX - rect.left) * sx, y: (clientY - rect.top) * sy };
    }
    /** A pointer move keeps its position; the read-out runs once per animation frame. */
    #move(event) {
      if (!this.#svg?.contains(event.target)) {
        this.#cancelFrame();
        this.#hideTooltip();
        return;
      }
      this.#pointerInside = true;
      if (!this.#options.readout) return;
      this.#pending = { clientX: event.clientX, clientY: event.clientY };
      if (this.#frame !== null) return;
      const view = this.#document.defaultView;
      if (typeof view?.requestAnimationFrame === "function") {
        const id = view.requestAnimationFrame(() => this.#flush());
        this.#frame = () => view.cancelAnimationFrame?.(id);
      } else {
        const id = setTimeout(() => this.#flush(), 16);
        this.#frame = () => clearTimeout(id);
      }
    }
    /** The read-out of the last pointer move, unless the pointer left meanwhile. */
    #flush() {
      this.#frame = null;
      const pending2 = this.#pending;
      this.#pending = null;
      if (pending2 === null || this.#disposed || !this.#svg) return;
      this.#readout(this.#point(pending2), pending2, false);
    }
    /** Cancels the read-out of a pending pointer move. */
    #cancelFrame() {
      this.#frame?.();
      this.#frame = null;
      this.#pending = null;
    }
    /** The pointer left the container. */
    #leave() {
      this.#pointerInside = false;
      this.#cancelFrame();
      this.#hideTooltip();
    }
    /** The read-out at a pixel: the selected group first, then every shown group. */
    #readout(point, at, announce) {
      let hit = this.#selected !== null ? this.#pick(point, "selected") : null;
      hit ??= this.#pick(point, "visible");
      if (!hit) {
        this.#hideTooltip();
        return;
      }
      this.#lastReadout = { point, at: { clientX: at.clientX, clientY: at.clientY } };
      this.#showTooltip(hit, at, announce);
    }
    /**
     * Whether a filter keeps a legend group: `visible` every shown group and the elements in no
     * group, `selected` the selected group alone.
     */
    #keeps(key) {
      const selected = this.#selected;
      const hidden = this.#hidden;
      return key === "selected" ? (group) => group !== null && group === selected : (group) => group === null || !hidden.has(group);
    }
    /** Whether the filter `key` keeps every element, so the drawn figure answers it. */
    #unfiltered(key) {
      return key === "visible" && this.#hidden.size === 0;
    }
    /**
     * The nearest point the filter `key` keeps within the reach of `(x, y)`: the nearest of the
     * panel under the pointer, else of a panel the pointer is near.
     */
    #pick({ x, y }, key) {
      if (this.#unfiltered(key)) return this.#figure.pick(x, y, RADIUS);
      const keeps = this.#keeps(key);
      for (const drawn of plotsAt(this.#geometry, x, y, RADIUS)) {
        const picker = this.#picker(key, drawn.id);
        let hit;
        if (picker) {
          hit = picker.figure.pick(x - drawn.rect.x + picker.rect.x, y - drawn.rect.y + picker.rect.y, RADIUS);
        } else {
          hit = this.#figure.pick(x, y, RADIUS);
          if (hit && (hit.plot !== drawn.id || !keeps(hit.legend ?? null))) hit = null;
        }
        if (hit) return hit;
      }
      return null;
    }
    /**
     * The prepared figure of the filter `key` of one plot, or `null` when the plot is laid out
     * otherwise than in the drawn figure (the drawn figure is filtered then).
     */
    #picker(key, id) {
      const cache = `${key}\0${id}`;
      if (this.#pickers.has(cache)) return this.#pickers.get(cache);
      const keeps = this.#keeps(key);
      let picker = null;
      let figure = null;
      try {
        figure = this.#plot.prepare(filteredSpec(this.#spec, this.#geometry, (element) => keeps(groupOf(element)), id));
        const geometry = figure.geometry();
        if (sameLayout(this.#geometry, geometry, id)) {
          picker = { figure, rect: geometry.plots.find((plot) => plot.id === id).rect };
        }
      } catch {
      }
      if (picker === null) figure?.dispose();
      this.#pickers.set(cache, picker);
      return picker;
    }
    /** Frees the prepared figures of the filters, which a change of the state outdates. */
    #releasePickers() {
      this.#cancelIdle();
      for (const picker of this.#pickers.values()) picker?.figure.dispose();
      this.#pickers.clear();
    }
    /**
     * Prepares the filtered figures the state needs in idle time, one plot per idle callback, so
     * the first pointer move after a toggle or a selection does not prepare them.
     */
    #prefetch() {
      this.#cancelIdle();
      if (this.#disposed || !(this.#options.readout || this.#options.select)) return;
      const keys = ["visible", "selected"].filter(
        (key) => !this.#unfiltered(key) && (key === "visible" || this.#selected !== null)
      );
      const work = keys.flatMap((key) => this.#geometry.plots.map((plot) => [key, plot.id]));
      const view = this.#document.defaultView;
      const step = () => {
        this.#idle = null;
        if (this.#disposed) return;
        const next = work.shift();
        if (!next) return;
        this.#picker(...next);
        schedule();
      };
      const schedule = () => {
        if (work.length === 0) return;
        if (typeof view?.requestIdleCallback === "function") {
          const id = view.requestIdleCallback(step);
          this.#idle = () => view.cancelIdleCallback?.(id);
        } else {
          const id = setTimeout(step, 0);
          this.#idle = () => clearTimeout(id);
        }
      };
      schedule();
    }
    /** Cancels the preparation in idle time. */
    #cancelIdle() {
      this.#idle?.();
      this.#idle = null;
    }
    /** The tooltip, created on first use, positioned in the container. */
    #tooltipElement() {
      if (this.#tooltip) return this.#tooltip;
      const view = this.#document.defaultView;
      const position = view?.getComputedStyle?.(this.#container).position ?? this.#container.style.position;
      if (!position || position === "static") {
        this.#position = this.#container.style.position ?? "";
        this.#container.style.position = "relative";
      }
      const tooltip = this.#document.createElement("div");
      tooltip.className = TOOLTIP;
      tooltip.setAttribute("role", "status");
      tooltip.setAttribute("aria-live", "off");
      tooltip.hidden = true;
      this.#container.append(tooltip);
      this.#tooltip = tooltip;
      return tooltip;
    }
    /**
     * Shows the read-out of a hit next to the pointer `at`; `announce` (a click) makes it a polite
     * live region, a hover does not, so a moving pointer is not read aloud.
     */
    #showTooltip(hit, at, announce) {
      const tooltip = this.#tooltipElement();
      tooltip.setAttribute("aria-live", announce ? "polite" : "off");
      const key = `${hit.plot}\0${hit.element}\0${hit.index}`;
      if (key !== this.#shown || announce) {
        const { plot, element } = this.#elements.get(hit.element) ?? { plot: {}, element: { kind: "" } };
        const label = this.#document.createElement("div");
        label.className = `${TOOLTIP}-label`;
        label.textContent = hit.label ?? element.label ?? hit.element;
        const rows = readoutLines(hit, plot, element, this.#options.format).map(([name, value]) => {
          const row = this.#document.createElement("div");
          row.className = `${TOOLTIP}-row`;
          const span = this.#document.createElement("span");
          span.className = `${TOOLTIP}-name`;
          span.textContent = `${name}: `;
          row.append(span, value);
          return row;
        });
        tooltip.replaceChildren(label, ...rows);
        this.#shown = key;
      }
      tooltip.hidden = false;
      const box = this.#container.getBoundingClientRect?.() ?? { left: 0, top: 0 };
      const left = at.clientX - box.left - (this.#container.clientLeft || 0);
      const top = at.clientY - box.top - (this.#container.clientTop || 0);
      const width = tooltip.offsetWidth || 0;
      const height = tooltip.offsetHeight || 0;
      const room = this.#container.clientWidth || Infinity;
      const x = left + OFFSET + width > room ? Math.max(0, left - OFFSET - width) : left + OFFSET;
      const y = top - OFFSET - height >= 0 ? top - OFFSET - height : top + OFFSET;
      tooltip.style.left = `${Math.round(x)}px`;
      tooltip.style.top = `${Math.round(y)}px`;
    }
    /** Hides the read-out. */
    #hideTooltip() {
      this.#lastReadout = null;
      if (!this.#tooltip) return;
      this.#tooltip.hidden = true;
      this.#shown = null;
    }
  };
  function attachFigure(container, plot, spec, options = {}) {
    return new FigureHandle(container, plot, spec, options);
  }

  // hydrate.mjs
  var SPEC_SRC = "data-figure-spec-src";
  var MARGIN = "600px";
  var pending = /* @__PURE__ */ new WeakMap();
  function figureSpec(script, spec) {
    const entry = script && pending.get(script);
    if (!entry) {
      console.warn("a spec of a figure arrived without its figure");
      return null;
    }
    pending.delete(script);
    script.remove();
    return attach(entry.figure, entry.plot, spec);
  }
  function attach(figure, plot, spec) {
    const key = figure.getAttribute("data-figure");
    try {
      const handle = attachFigure(figure, plot, spec);
      figure.setAttribute("data-hydrated", "");
      return handle;
    } catch (error) {
      console.warn(`figure ${key} stays static: ${error?.message ?? error}`);
      return null;
    }
  }
  function load(figure, plot, document) {
    const key = figure.getAttribute("data-figure");
    const url = figure.getAttribute(SPEC_SRC);
    const script = document.createElement("script");
    pending.set(script, { figure, plot });
    script.addEventListener("error", () => {
      pending.delete(script);
      script.remove();
      console.warn(`figure ${key} stays static: its spec '${url}' did not load`);
    });
    script.src = url;
    script.async = true;
    (document.head ?? document.body ?? document.documentElement).append(script);
    return script;
  }
  function observe(figures, plot, document) {
    if (typeof IntersectionObserver !== "function") {
      for (const figure of figures) load(figure, plot, document);
      return;
    }
    const observer = new IntersectionObserver(
      (entries) => {
        for (const entry of entries) {
          if (!entry.isIntersecting) continue;
          observer.unobserve(entry.target);
          load(entry.target, plot, document);
        }
      },
      { rootMargin: MARGIN }
    );
    for (const figure of figures) observer.observe(figure);
  }
  async function hydrateFigures(root = globalThis.document, options = {}) {
    const figures = [...root.querySelectorAll("figure[data-figure]:not([data-hydrated])")];
    const inline = [];
    const beside = [];
    for (const figure of figures) {
      const script = [...figure.children].find(
        (child) => child.localName === "script" && child.hasAttribute("data-figure-spec")
      );
      if (script) inline.push({ figure, script });
      else if (figure.hasAttribute(SPEC_SRC)) beside.push(figure);
    }
    if (!inline.length && !beside.length) return [];
    const plot = options.plot ?? await loadPlot(options.wasm);
    const handles = [];
    for (const { figure, script } of inline) {
      let spec;
      try {
        spec = JSON.parse(script.textContent);
      } catch (error) {
        console.warn(`figure ${figure.getAttribute("data-figure")} stays static: ${error?.message ?? error}`);
        continue;
      }
      const handle = attach(figure, plot, spec);
      if (handle) handles.push(handle);
    }
    if (beside.length) observe(beside, plot, root.ownerDocument ?? root);
    return handles;
  }

  // fitproblem.mjs
  var FIT_CONVERGED = Object.freeze([
    "SolverConverged",
    "RelativeCostTolerance",
    "RelativeParamTolerance",
    "RelativeCostAndParamTolerance",
    "PopulationConverged",
    "GradientTolerance",
    "RelativeGradientTolerance",
    "ProjectedGradientTolerance",
    "ParamTolerance",
    "CostTolerance",
    "SimplexTolerance",
    "CmaEsTolerance",
    "RhoTolerance",
    "MeshTolerance"
  ]);
  var FIT_METHODS = Object.freeze({
    trust_region: Object.freeze({
      kind: "least_squares",
      settings: Object.freeze(["max_iterations", "max_seconds", "gradient_tolerance", "step_tolerance", "cost_tolerance", "max_evaluations", "loss", "f_scale", "x_scale", "diff_step", "automatic_diff_step", "hessian", "subproblem"]),
      options: Object.freeze([]),
      uses_start: true,
      finite_bounds: false
    }),
    levenberg_marquardt: Object.freeze({
      kind: "least_squares",
      settings: Object.freeze(["max_iterations", "max_seconds", "gradient_tolerance", "step_tolerance", "cost_tolerance"]),
      options: Object.freeze(["tau", "rstep", "theta"]),
      uses_start: true,
      finite_bounds: false
    }),
    differential_evolution: Object.freeze({
      kind: "global",
      settings: Object.freeze(["max_iterations", "max_seconds", "gradient_tolerance", "step_tolerance", "cost_tolerance", "max_evaluations", "x_scale", "diff_step", "automatic_diff_step", "hessian", "subproblem"]),
      options: Object.freeze(["seed", "population", "f", "dither", "cr", "tol", "atol", "polish"]),
      uses_start: false,
      finite_bounds: true
    }),
    lbfgsb: Object.freeze({
      kind: "gradient",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations", "gradient_tolerance", "cost_tolerance"]),
      options: Object.freeze(["memory"]),
      uses_start: true,
      finite_bounds: false
    }),
    tnc: Object.freeze({
      kind: "gradient",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations", "gradient_tolerance"]),
      options: Object.freeze(["memory", "max_cg_iterations", "cg_tolerance", "difference_step"]),
      uses_start: true,
      finite_bounds: false
    }),
    slsqp: Object.freeze({
      kind: "gradient",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["accuracy", "max_subproblem_iterations"]),
      uses_start: true,
      finite_bounds: false
    }),
    bobyqa: Object.freeze({
      kind: "derivative_free",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["initial_radius", "final_radius", "interpolation_points"]),
      uses_start: true,
      finite_bounds: false
    }),
    cobyla: Object.freeze({
      kind: "derivative_free",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["initial_radius", "final_radius"]),
      uses_start: true,
      finite_bounds: false
    }),
    nelder_mead: Object.freeze({
      kind: "derivative_free",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["adaptive", "simplex_size_tolerance", "simplex_cost_tolerance"]),
      uses_start: true,
      finite_bounds: false
    }),
    mads: Object.freeze({
      kind: "derivative_free",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["initial_poll_size", "minimum_poll_size"]),
      uses_start: true,
      finite_bounds: false
    }),
    cma_es: Object.freeze({
      kind: "global",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["seed", "sigma", "population", "distribution_tolerance"]),
      uses_start: true,
      finite_bounds: false
    }),
    particle_swarm: Object.freeze({
      kind: "global",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["seed", "swarm_size", "inertia", "cognitive", "social"]),
      uses_start: false,
      finite_bounds: true
    }),
    direct: Object.freeze({
      kind: "global",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["epsilon", "radius_tolerance", "volume_tolerance"]),
      uses_start: false,
      finite_bounds: true
    }),
    gbnm: Object.freeze({
      kind: "global",
      settings: Object.freeze(["max_iterations", "max_seconds", "max_evaluations"]),
      options: Object.freeze(["seed", "restart_candidates", "initial_simplex_fraction"]),
      uses_start: true,
      finite_bounds: true
    })
  });

  // petab.mjs
  var PETAB_EXPORTS = [
    "allocate",
    "deallocate",
    "memory",
    "petab_open",
    "petab_model",
    "petab_requests",
    "petab_draw_starts",
    "petab_evaluate",
    "petab_close"
  ];
  var FIT_EXPORTS = [
    "petab_fit_open",
    "petab_fit_ask",
    "petab_fit_tell",
    "petab_fit_stop",
    "petab_fit_close"
  ];
  var ANALYSIS_EXPORTS = [
    "petab_analysis_open",
    "petab_analysis_ask",
    "petab_analysis_tell",
    "petab_analysis_close",
    "petab_sensitivity_design",
    "petab_sensitivity_indices",
    "petab_predict_requests",
    "petab_predict"
  ];
  var SAMPLE_EXPORTS = [
    "petab_sample_open",
    "petab_sample_ask",
    "petab_sample_tell",
    "petab_sample_stop",
    "petab_sample_close"
  ];
  var START_SAMPLINGS = Object.freeze(["uniform", "prior"]);
  var ENSEMBLE_EXPORTS = ["petab_ensemble_open", "petab_ensemble_ask", "petab_ensemble_tell", "petab_ensemble_close"];
  var SELECT_EXPORTS = ["petab_select_open", "petab_select_ask", "petab_select_tell", "petab_select_close"];
  var SELECT_METHODS = ["forward", "backward", "lateral", "bruteForce", "famos"];
  var FAMOS_METHODS = ["forward", "backward", "lateral", "mostDistant"];
  var SELECT_CRITERIA = ["AIC", "AICc", "BIC"];
  var SAMPLE_METHODS = ["adaptiveMetropolis", "parallelTempering", "adaptiveParallelTempering", "ensemble", "nuts"];
  var SENSITIVITY_BATCH = 1024;
  var POOL_WINDOW = 256;
  var PetabError = class extends Error {
    constructor(message) {
      super(message);
      this.name = "PetabError";
    }
  };
  function number(value) {
    return typeof value === "number" ? value : Number(value);
  }
  function numbers(values) {
    return Float64Array.from(values, number);
  }
  function fileText(name, content) {
    if (typeof content === "string") return content;
    if (content instanceof ArrayBuffer || ArrayBuffer.isView(content)) {
      return new TextDecoder("utf-8", { fatal: true }).decode(content);
    }
    throw new TypeError(`the file ${name} is neither text nor bytes`);
  }
  function yamlName(names, yaml) {
    if (yaml !== void 0) {
      if (!names.includes(yaml)) throw new PetabError(`the files have no ${yaml}`);
      return yaml;
    }
    const candidates = names.filter((name) => /\.ya?ml$/i.test(name));
    if (candidates.length !== 1) {
      throw new PetabError(
        `name the YAML file of the problem (yaml), the files have ${candidates.length} of them`
      );
    }
    return candidates[0];
  }
  function openOptions({ parameterJacobian, relativeTolerance, absoluteTolerance, dataAtChange, extension, seed, ...rest }) {
    const unknown = Object.keys(rest);
    if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
    const options = {};
    if (parameterJacobian !== void 0) options.parameter_jacobian = parameterJacobian;
    if (relativeTolerance !== void 0) options.relative_tolerance = relativeTolerance;
    if (absoluteTolerance !== void 0) options.absolute_tolerance = absoluteTolerance;
    if (dataAtChange !== void 0) options.data_at_change = dataAtChange;
    if (extension !== void 0) options.extension = extension;
    return withSeed(JSON.stringify(options), seedDigits(seed, "the seed of a PEtab problem"));
  }
  var Interface = class {
    constructor(compiler) {
      const exports = compiler?.exports;
      const missing = PETAB_EXPORTS.filter((name) => exports?.[name] === void 0);
      if (missing.length > 0) {
        throw new Error(
          `compiler.wasm does not export ${missing.join(", ")}: it is built without the feature petab`
        );
      }
      this.exports = exports;
    }
    /**
     * Calls a function of the module which writes `words` words of buffers to `out`, with the
     * arguments `head` and the buffers of `inputs`; gives the status and the bytes of the buffers
     * it wrote. Every buffer of the call is freed, whatever the call throws.
     */
    call(name, head, inputs, words) {
      return withBuffers(this.exports, "compiler.wasm", (buffers) => {
        const pointers = inputs.map((bytes) => buffers.put(bytes));
        const out = buffers.allocate(4 * words);
        const status = this.exports[name](...head, ...pointers.flat(), out);
        return { status, answers: buffers.results(out, words / 2) };
      });
    }
    /** A call of a JSON answer: the parsed answer, or the message as a `PetabError`. */
    json(name, head, inputs) {
      const { status, answers } = this.call(name, head, inputs, 2);
      const text2 = new TextDecoder().decode(answers[0]);
      if (status !== 1) throw new PetabError(text2 || `${name} failed`);
      return parseJson(text2);
    }
  };
  function isFailure(error) {
    return error instanceof EngineError || error?.name === "EngineError";
  }
  var nextPoolKey = 0;
  var PetabProblem = class _PetabProblem {
    constructor(api, summary, engine) {
      this.api = api;
      this.handle = summary.handle;
      this.models = summary.models;
      this.parameters = summary.parameters;
      this.nominal = numbers(summary.nominal);
      this.lower = numbers(summary.lower);
      this.upper = numbers(summary.upper);
      this.nSimulations = summary.simulations;
      this.nMeasurements = summary.measurements;
      this.identity = Object.freeze({ ...summary.identity, parameters: Object.freeze([...summary.identity.parameters]) });
      this.tables = tablesOf(summary.tables);
      this.networks = summary.networks ?? [];
      const defaults = summary.defaults;
      this.defaults = {
        relativeTolerance: number(defaults.relative_tolerance),
        absoluteTolerance: defaults.absolute_tolerance === null ? null : number(defaults.absolute_tolerance),
        fitTolerance: number(defaults.fit_tolerance),
        maxIterations: defaults.max_iterations ?? null
      };
      this.engine = engine;
      this.closed = false;
    }
    /** Throws for a closed problem. */
    checkOpen() {
      if (this.closed) throw new Error("the problem is closed");
    }
    /** The JSON of a point: `null` for the nominal values. */
    point(x) {
      if (x === void 0 || x === null) return null;
      const values = Array.from(x);
      if (values.length !== this.parameters.length) {
        throw new TypeError(
          `the problem estimates ${this.parameters.length} parameters and the point has ${values.length} values`
        );
      }
      if (values.some((value) => typeof value !== "number" || !Number.isFinite(value))) {
        throw new TypeError("the values of a point are finite numbers");
      }
      return values;
    }
    /** Export all fitted and frozen SciML weights as one HDF5 Uint8Array. */
    networkArrays(x) {
      this.checkOpen();
      const input = new TextEncoder().encode(JSON.stringify(this.point(x)));
      const { status, answers } = this.api.call("petab_network_arrays", [this.handle], [input], 2);
      if (status !== 1) throw new PetabError(new TextDecoder().decode(answers[0]));
      return answers[0];
    }
    /**
     * The requests of `simulation/1` of the simulations at a point (the nominal values without
     * one), each `{ model, request }` with the index of its model.
     */
    requests(x) {
      this.checkOpen();
      const point = this.point(x);
      const text2 = point === null ? "" : JSON.stringify(point);
      return this.api.json("petab_requests", [this.handle], [new TextEncoder().encode(text2)]);
    }
    /**
     * Simulates every simulation of the problem at a point (the nominal values without one):
     * `[{ model, request, result }]` in the order of the simulations, the result
     * `{ columns, nRows, values }` of the loader or `{ error }`, the message of an engine which
     * failed. `signal` aborts the simulations not yet done.
     */
    async simulations(x, { signal } = {}) {
      const planned = this.requests(x);
      const results = await this.engine.simulate(planned, signal);
      return planned.map(({ model, request }, k) => ({ model, request, result: results[k] }));
    }
    /**
     * Evaluates the problem at a point (the nominal values without one), from the simulations of
     * `simulations` at that point when given, else from its own: `llh`, `chi2`, `logPrior`,
     * `logPriors` (by parameter), `unnormLogPosterior`, `simulated`, `sigma` and
     * `logLikelihoods` (per measurement, `Float64Array`s), `failures`
     * (`[{ simulation, message }]`) and `simulationTable`, the text
     * of the simulation table of PEtab. A simulation which failed gives `NaN` for its
     * measurements, and so a log-likelihood of `NaN`.
     */
    async evaluate(x, { simulations, signal } = {}) {
      const point = this.point(x);
      const done = simulations ?? await this.simulations(point ?? void 0, { signal });
      return this.evaluateSimulations(point, done);
    }
    /** The evaluation from the simulations at a point, see `evaluate`; synchronous. */
    evaluateSimulations(x, simulations) {
      this.checkOpen();
      const point = this.point(x);
      if (!Array.isArray(simulations) || simulations.length !== this.nSimulations) {
        throw new TypeError(`the problem has ${this.nSimulations} simulations`);
      }
      const { results, bytes } = encodeResults(simulations.map(({ result }) => result));
      const input = new TextEncoder().encode(JSON.stringify({ x: point, results }));
      const answer = this.api.json("petab_evaluate", [this.handle], [input, bytes]);
      return {
        llh: number(answer.llh),
        chi2: number(answer.chi2),
        logPrior: number(answer.log_prior),
        logPriors: Object.fromEntries(answer.log_priors.map(([id, value]) => [id, number(value)])),
        unnormLogPosterior: number(answer.unnorm_log_posterior),
        simulated: numbers(answer.simulated),
        sigma: numbers(answer.sigma),
        logLikelihoods: numbers(answer.log_likelihoods),
        failures: answer.failures.map(([simulation, message]) => ({ simulation, message })),
        simulationTable: answer.simulation_table
      };
    }
    /**
     * Fits the estimated parameters: the maximum likelihood estimate of a problem without priors,
     * the maximum a posteriori estimate of one with, by the optimizers of `sbmlsim-fit` in
     * `compiler.wasm` whose simulations the engine of the problem runs. A fit from the nominal
     * values with the default settings is the fit of `sbmlsim-core petab --fit`.
     *
     * The default uses forward differences, as on the command line. Forward sensitivities
     * integrate the derivatives with the states in one simulation per condition and Jacobian.
     *
     * @param {object} [options]
     * @param {"auto"|"sensitivities"|"differenceQuotient"} [options.jacobian] the method for derivatives
     * @param {number|ArrayLike<number>[]} [options.starts] the points the fits start from, the
     *   values of the estimated parameters, or their number: the nominal values and the points of
     *   `drawStarts(starts - 1, { seed, sampling })`; the nominal values alone without it
     * @param {number|bigint} [options.seed] the seed of the drawn starts (0)
     * @param {"uniform"|"prior"} [options.sampling] how the starts are drawn (since 0.81.0):
     *   uniformly in the space the optimizer searches (`log10` of a parameter of positive
     *   bounds, `"uniform"`, the default), or from the priors of the parameters truncated at
     *   their bounds (`"prior"`), uniformly for a parameter without one
     * @param {string|object} [options.algorithm] the optimizer, trust region reflective
     *   (`"trustRegion"`) by default: the name in camel case of one of `FIT_METHODS` of
     *   `fitproblem.mjs` (`"levenbergMarquardt"`, `"lbfgsb"`, `"tnc"`, `"slsqp"`, `"bobyqa"`,
     *   `"cobyla"`, `"nelderMead"`, `"mads"`, `"cmaEs"`, `"particleSwarm"`, `"direct"`,
     *   `"gbnm"`), or a block of that name with its options in camel case
     *   (`{ differentialEvolution: { seed, population, f, cr, polish } }`,
     *   `{ cmaEs: { seed: 7, population: 12 } }`), see the optimizers of `fit/1`. A generation of
     *   a population (`differentialEvolution`, `cmaEs`, `particleSwarm`, `direct`) is one step
     *   whose simulations run next to each other on the workers; an optimizer refuses a setting
     *   it would ignore
     * @param {number} [options.maxIterations] the iterations of a fit (100)
     * @param {"gaussNewton"|"bfgs"} [options.hessian] the Hessian of the model of the trust
     *   region, the `hessian` of `fit/1`: the Gauss-Newton matrix, the default of
     *   a fit of every parameter, or a BFGS approximation, the default of a hierarchical fit
     * @param {"exact"|"twoDimensional"} [options.subproblem] how the trust region solves the
     *   subproblem of a step, the `subproblem` of `fit/1`: exactly, as scipy, or in the subspace
     *   of the Newton step and the gradient, as fides: the subspace by default with the
     *   Gauss-Newton model, the exact subproblem with the BFGS one
     * @param {number} [options.maxEvaluations] the evaluations of the cost a fit may take, the
     *   `max_evaluations` of `fit/1` (`max_nfev` of the trust region)
     * @param {number} [options.gradientTolerance] the tolerance of the scaled gradient (`gtol`)
     * @param {number} [options.stepTolerance] the relative tolerance of the step (`xtol`)
     * @param {number} [options.costTolerance] the relative tolerance of the cost (`ftol`); each
     *   of the three tolerances is (since 0.41.0) the relative tolerance of the integrator of the
     *   problem, at least `1e-8`, when it is not given, so a fit stops at the noise of its
     *   simulations (`RelativeCostTolerance`, `RelativeParamTolerance`,
     *   `RelativeCostAndParamTolerance`) instead of chasing it
     * @param {number} [options.maxSeconds] the time the fits may take, measured by the page,
     *   after which they stop at the best point they reached
     * @param {AbortSignal} [options.signal] stops the fits at their next step, with the best
     *   point they reached
     * @param {boolean} [options.hierarchical] fits hierarchically (false): the offsets, scalings
     *   and sigmas the problem marks (the column `parameterType` of its parameter table) are
     *   solved in closed form at every evaluation and the optimizer searches the other estimated
     *   parameters, the fit of `sbmlsim-core petab --fit --hierarchical`; `x` holds every
     *   estimated parameter still, the inner ones at their optimum, the ones of the evaluation
     *   the fit ended at. A start which ends where a condition of an inner measurement fails to
     *   integrate is a failed run of that error. The inner parameters of a start are ignored
     * @param {(step: {start: number, step: number, simulations: number, seconds: number,
     *   iteration: number|null, cost: number|null, objective: number|null, done: boolean}) => void} [options.onStep]
     *   called after the simulations of every step of every fit, with the iteration its optimizer
     *   is at once it took them, the `cost` of its point there and the `objective` of PEtab of
     *   that point (`null` before the fit evaluated its start); a step which ends no iteration
     *   reports the iteration of the one before, and the last step of a fit is `done`
     * @returns {Promise<{x: Float64Array, innerParameters: string[], objective: number,
     *   cost: number, iterations: number,
     *   evaluations: number, jacobians: number, status: string, polishStatus: string|null,
     *   simulations: number, seconds: number, start: Float64Array, trace: Float64Array,
     *   runs: object[]}>} the best fit (`innerParameters` the ids of the inner parameters of a
     *   hierarchical fit, empty for a fit of every parameter; `status` one name of the optimizer, of an evolution the
     *   one of its population, `polishStatus` the status of its polish), the one of the
     *   lowest `objective` (the negative log posterior, the negative log-likelihood of a problem
     *   without priors), and every fit as `runs`, in the order of the starts; the `trace` of a
     *   fit is its cost at the start and after every iteration, `iterations + 1` costs; a start
     *   which a failure of the engine other than a failed integration ended is a run of the
     *   status `Failed` at its start, of an infinite objective, an empty trace and the message
     *   of the failure as its `error` (`null` for every other run)
     * @throws {PetabError} when every start failed, with the error of the first
     */
    async fit(options = {}) {
      this.checkOpen();
      const missing = FIT_EXPORTS.filter((name) => this.api.exports[name] === void 0);
      if (missing.length > 0) {
        throw new Error(
          `compiler.wasm does not export ${missing.join(", ")}: it is built without the feature fit`
        );
      }
      const { starts, seed = 0, sampling = "uniform", maxSeconds, signal, onStep, hierarchical = false, jacobian = "auto", ...rest } = options;
      if (typeof hierarchical !== "boolean") throw new TypeError("hierarchical is a boolean");
      if (!["auto", "sensitivities", "differenceQuotient"].includes(jacobian)) {
        throw new TypeError("jacobian must be auto, sensitivities or differenceQuotient");
      }
      const derivative = jacobian === "differenceQuotient" ? "difference_quotient" : jacobian;
      const settings = fitSettings(rest);
      const points = this.starts(starts, seed, sampling);
      const began = performance.now();
      const fits = [];
      try {
        for (const start of points) {
          const input = new TextEncoder().encode(JSON.stringify({ settings, start: Array.from(start), run: fits.length, hierarchical, jacobian: derivative }));
          fits.push({ start, ...this.api.json("petab_fit_open", [this.handle], [input]) });
        }
      } catch (error) {
        for (const { fit } of fits) this.api.exports.petab_fit_close(fit);
        throw error;
      }
      const stopAll = () => {
        for (const { fit } of fits) this.api.exports.petab_fit_stop(fit);
      };
      if (maxSeconds !== void 0 && !(maxSeconds >= 0)) {
        throw new TypeError("maxSeconds is a number of seconds");
      }
      let stopped = false;
      const check = () => {
        const late = maxSeconds !== void 0 && performance.now() - began >= 1e3 * maxSeconds;
        if (!stopped && (signal?.aborted || late)) {
          stopped = true;
          for (const { fit } of fits) this.api.exports.petab_fit_stop(fit);
        }
      };
      try {
        const running = fits.map(
          (fit, k) => this.run(fit, k, { began, onStep, check }).catch((error) => {
            stopped = true;
            stopAll();
            throw error;
          })
        );
        const settled = await Promise.allSettled(running);
        const refused = settled.find(({ status }) => status === "rejected");
        if (refused) throw refused.reason;
        const runs = settled.map(({ value }) => value);
        if (runs.every(({ error }) => error !== null)) throw new PetabError(runs[0].error);
        const best = runs.reduce((a, b) => b.objective < a.objective || Number.isNaN(a.objective) ? b : a);
        return { ...best, seconds: (performance.now() - began) / 1e3, runs };
      } finally {
        for (const { fit } of fits) this.api.exports.petab_fit_close(fit);
      }
    }
    /**
     * The starts of a fit: the points given, or the nominal values and `starts - 1` points of
     * `drawStarts`.
     *
     * @param {number|ArrayLike<number>[]|undefined} starts the points, their number, or none for
     *   the nominal values
     * @param {number|bigint} [seed] the seed of the drawn points (0)
     * @param {"uniform"|"prior"} [sampling] how they are drawn (`"uniform"`)
     * @returns {Float64Array[]} the starts
     */
    starts(starts, seed = 0, sampling = "uniform") {
      if (starts === void 0) return [this.nominal];
      if (typeof starts === "number") {
        if (!Number.isInteger(starts) || starts < 1) throw new TypeError("starts is a number of starts or a list of points");
        return [this.nominal, ...this.drawStarts(starts - 1, { seed, sampling })];
      }
      if (!Array.isArray(starts) || starts.length === 0) throw new TypeError("starts is a number of starts or a list of points");
      return starts.map((start) => Float64Array.from(this.point(start)));
    }
    /**
     * Points drawn with a seed, the values of the estimated parameters (since 0.81.0): with
     * `sampling` `"uniform"` every parameter uniformly in the space of the fit (`log10` of a
     * parameter of positive bounds), with `"prior"` every parameter with a prior from its prior
     * truncated at its bounds and every other one uniformly. `compiler.wasm` draws them
     * (`Plan::draw_starts` of `sbmlsim-petab`), so a seed gives the points of python
     * (`PetabProblem.draw_starts`) and of the command line to the bit, and the first `k` of
     * `count` points are the `k` points of the seed. The starts of `fit`, and of the chains of
     * `sample`: `problem.sample(problem.drawStarts(8, { sampling: "prior" }))`.
     *
     * @param {number} count the number of points
     * @param {{seed?: number|bigint, sampling?: "uniform"|"prior"}} [options] the seed (0) and
     *   how the points are drawn (`"uniform"`)
     * @returns {Float64Array[]} the points
     * @throws {PetabError} for a parameter drawn uniformly whose bounds are not finite
     */
    drawStarts(count, { seed = 0, sampling = "uniform", ...rest } = {}) {
      this.checkOpen();
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      if (!Number.isInteger(count) || count < 0) throw new TypeError("count is a number of points");
      if (!START_SAMPLINGS.includes(sampling)) throw new TypeError(`sampling is one of ${START_SAMPLINGS.join(", ")}`);
      const input = stringifyJson({ count, seed: BigInt(seedDigits(seed, "seed")), sampling });
      const answer = this.api.json("petab_draw_starts", [this.handle], [new TextEncoder().encode(input)]);
      return answer.starts.map(numbers);
    }
    /** Runs one fit to its end: asks, simulates on the engine of the problem, tells. */
    async run({ fit, offset, start }, k, { began, onStep, check }) {
      let simulations = 0;
      const shift = number(offset);
      const ask = () => {
        this.checkOpen();
        check();
        return this.api.json("petab_fit_ask", [fit], []);
      };
      let answer = ask();
      for (let step = 1; answer.done === void 0; step += 1) {
        const results = await this.engine.simulate(answer.simulate);
        simulations += results.length;
        const encoded = encodeResults(results);
        const input = new TextEncoder().encode(JSON.stringify({ results: encoded.results }));
        const { status, answers } = this.api.call("petab_fit_tell", [fit], [input, encoded.bytes], 2);
        if (status !== 1) throw new PetabError(new TextDecoder().decode(answers[0]) || "petab_fit_tell failed");
        await yieldToHost();
        answer = ask();
        const at = answer.done ?? answer;
        const iteration = answer.done?.iterations ?? at.iteration ?? null;
        const cost = at.cost === null || at.cost === void 0 ? null : number(at.cost);
        onStep?.({
          start: k,
          step,
          simulations,
          seconds: (performance.now() - began) / 1e3,
          iteration,
          cost,
          objective: cost === null ? null : cost - shift,
          done: answer.done !== void 0
        });
      }
      const done = answer.done;
      return {
        x: numbers(done.x),
        innerParameters: done.inner_parameters,
        objective: number(done.objective),
        cost: number(done.cost),
        offset: shift,
        iterations: done.iterations,
        evaluations: done.evaluations,
        jacobians: done.jacobians,
        status: done.status,
        polishStatus: done.polish_status ?? null,
        simulations,
        start: Float64Array.from(start),
        trace: numbers(done.trace),
        error: done.error ?? null
      };
    }
    /** Throws for a `compiler.wasm` without the analyses, the feature `fit`. */
    checkAnalyses() {
      this.checkOpen();
      const missing = ANALYSIS_EXPORTS.filter((name) => this.api.exports[name] === void 0);
      if (missing.length > 0) {
        throw new Error(
          `compiler.wasm does not export ${missing.join(", ")}: it is built without the feature fit`
        );
      }
    }
    /**
     * The profile likelihood of estimated parameters around a point (the nominal values without
     * one, usually the `x` of `fit`), the walk of `sbmlsim-petab` in `compiler.wasm` whose fits
     * the engine of the problem simulates: every point of a profile fits the other parameters
     * again, and a scan ends at the threshold of the confidence level, at a bound or after
     * `maxPoints`. The scans of all parameters walk next to each other, the simulations of their
     * next points on the workers of a pool at once. The answer is the input of `profiles` of
     * `createFitPlots` as it is.
     *
     * @param {ArrayLike<number>} [x] the point, the values of the estimated parameters
     * @param {object} [options]
     * @param {string[]} [options.parameters] the ids to profile, every estimated parameter without
     * @param {number} [options.alpha] the confidence level (0.95)
     * @param {number} [options.degreesOfFreedom] of the chi-squared threshold (1)
     * @param {number} [options.initialStep] the first step in the search space of a parameter
     *   without a standard error (0.1); else the first step is from its standard error
     * @param {number} [options.minStep] the smallest step (0.01)
     * @param {number} [options.maxStep] the largest step (1)
     * @param {number} [options.stepFactor] how the step grows and shrinks (2)
     * @param {number} [options.maxCostFraction] the largest rise of a step, of the threshold (0.2)
     * @param {number} [options.maxPoints] the most points of a scan (50)
     * @param {number} [options.flatness] the rise below which a profile is flat (0.05)
     * @param {boolean} [options.reoptimize] whether every point fits the others again (true)
     * @param {object} [options.optimizer] the settings of the fits of the points, the options
     *   `algorithm`, `maxIterations` and the tolerances of `fit`
     * @param {(point: {parameter: string, upwards: boolean, value: number, objective: number,
     *   converged: boolean, x: Float64Array, scansDone: number, scans: number}) => void} [options.onPoint]
     *   called with every point once it is walked, with the scans done of all
     * @param {AbortSignal} [options.signal] rejects with its reason at the next step
     * @returns {Promise<{threshold: number, minimum: number, level: number, parameters: string[],
     *   x: Float64Array, profiles: object[]}>} every profile with its `values`, `objectives`,
     *   `converged`, `paths` (the point of every value), `interval` (`null` for an end the
     *   profile does not reach) and `identifiability`
     */
    async profile(x, options = {}) {
      const {
        parameters = [],
        alpha,
        degreesOfFreedom,
        initialStep,
        minStep,
        maxStep,
        stepFactor,
        maxCostFraction,
        maxPoints,
        flatness,
        reoptimize,
        optimizer = {},
        onPoint,
        signal,
        ...rest
      } = options;
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      const walk = {
        alpha,
        degrees_of_freedom: degreesOfFreedom,
        initial_step: initialStep,
        min_step: minStep,
        max_step: maxStep,
        step_factor: stepFactor,
        max_cost_fraction: maxCostFraction,
        max_points: maxPoints,
        flatness,
        reoptimize
      };
      const settings = Object.fromEntries(Object.entries(walk).filter(([, value]) => value !== void 0));
      const analysis = { profile: { parameters, settings, optimizer: fitSettings(optimizer) } };
      const done = await this.analyze(x, analysis, { onPoint, signal });
      return analysisValue(done.profiles);
    }
    /**
     * The Fisher information at a point (the nominal values without one): `J'J` of the residuals
     * of the data in the space the fit searches the parameters, from the central differences of
     * the simulations, with the covariance,
     * the standard errors, the correlation and the confidence intervals of `level`. The answer
     * is the input of `correlation` of `createFitPlots` as it is.
     *
     * @param {ArrayLike<number>} [x] the point
     * @param {object} [options]
     * @param {number} [options.level] the level of the intervals (0.95)
     * @param {"auto"|"centralDifferences"} [options.jacobian] the central differences either way
     * @param {number} [options.step] the relative step, the cube root of the relative tolerance
     *   of the integrator without
     * @param {number} [options.rankTolerance] the relative tolerance of the spectrum (1e-8)
     * @param {AbortSignal} [options.signal] rejects with its reason at the next step
     * @returns {Promise<{parameters: string[], x: Float64Array, scales: string[], objective: number,
     *   n: number, information: Float64Array[], spectrum: Float64Array, rank: number,
     *   condition: number, covariance: Float64Array[], standardErrors: Float64Array,
     *   correlation: Float64Array[], intervals: Float64Array[], level: number, jacobian: string,
     *   step: number}>} the information, `NaN` for the errors of a parameter it does not determine
     */
    async fisher(x, options = {}) {
      const { level, jacobian = "auto", step, rankTolerance, signal, ...rest } = options;
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      const jacobians = { auto: "auto", centralDifferences: "central_differences" };
      if (jacobians[jacobian] === void 0) {
        throw new TypeError("Fisher jacobian is auto or centralDifferences");
      }
      const fisher = { jacobian: jacobians[jacobian] };
      if (level !== void 0) fisher.level = level;
      if (step !== void 0) fisher.step = step;
      if (rankTolerance !== void 0) fisher.rank_tolerance = rankTolerance;
      const done = await this.analyze(x, { fisher }, { signal });
      return analysisValue(done.fisher);
    }
    /** Runs an analysis of `compiler.wasm` ask/tell to its answer. */
    async analyze(x, analysis, { onPoint, signal }) {
      this.checkAnalyses();
      signal?.throwIfAborted();
      const input = new TextEncoder().encode(JSON.stringify({ x: this.point(x), analysis }));
      const { analysis: id } = this.api.json("petab_analysis_open", [this.handle], [input]);
      try {
        for (; ; ) {
          this.checkOpen();
          signal?.throwIfAborted();
          const answer = this.api.json("petab_analysis_ask", [id], []);
          for (const point of answer.points) onPoint?.(analysisValue(point));
          if (answer.done !== void 0) return answer.done;
          let results;
          try {
            results = await this.engine.simulate(answer.simulate, signal);
          } catch (error) {
            signal?.throwIfAborted();
            throw error;
          }
          const encoded = encodeResults(results);
          const told = new TextEncoder().encode(JSON.stringify({ results: encoded.results }));
          const { status, answers } = this.api.call("petab_analysis_tell", [id], [told, encoded.bytes], 2);
          if (status !== 1) {
            throw new PetabError(new TextDecoder().decode(answers[0]) || "petab_analysis_tell failed");
          }
          await yieldToHost();
        }
      } finally {
        this.api.exports.petab_analysis_close(id);
      }
    }
    /**
     * The global sensitivity of the objective and of the simulated values of observables at
     * their measurements over the bounds of the estimated parameters, uniform on the scale the
     * fit searches them (`log10` of a parameter of positive bounds): the design and the
     * estimators of `sbmlsim-sensitivity` in `compiler.wasm`, every point of the design evaluated
     * on the engine of the problem, on the workers of a pool next to each other. The answer of
     * Sobol is the input of `sensitivity` of `createFitPlots` as it is.
     *
     * @param {object} [options]
     * @param {"sobol"|"morris"} [options.method] the first order and total indices of Sobol from
     *   the design of Saltelli, or the elementary effects of Morris (sobol)
     * @param {number} [options.samples] the base samples of Sobol (512, `d + 2` evaluations each)
     *   or the trajectories of Morris (64, `d + 1` evaluations each)
     * @param {number} [options.levels] the levels of the grid of Morris (4)
     * @param {number|bigint} [options.seed] the seed of the design (0)
     * @param {boolean} [options.objective] whether the objective is an output (true)
     * @param {string[]} [options.observables] the observables whose simulated values are outputs
     * @param {number} [options.confLevel] the level of the intervals of the bootstrap (0.95)
     * @param {number} [options.resamples] the resamples of the bootstrap (100)
     * @param {(progress: {done: number, total: number, seconds: number}) => void} [options.onProgress]
     *   called after every batch of evaluated points
     * @param {AbortSignal} [options.signal] rejects with its reason at the next batch
     * @returns {Promise<{parameters: string[], method: string, lower: Float64Array,
     *   upper: Float64Array, scales: string[], evaluations: number, failed: number,
     *   outputs: object[], observables: object[]}>} the indices of every output (`S1`, `ST`,
     *   `S1Sd`, `STSd` and optional `S1Conf`, `STConf` of Sobol, `mu`, `muStar`, `sigma`, `muStarConf` of Morris), an
     *   observable over all its measurements, and of every observable at each of its
     *   measurements, one row per parameter; a point whose simulations failed is `failed`
     */
    async sensitivity(options = {}) {
      const {
        method,
        samples,
        levels,
        seed,
        objective,
        observables,
        confLevel,
        resamples,
        onProgress,
        signal,
        ...rest
      } = options;
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      this.checkAnalyses();
      signal?.throwIfAborted();
      const fields = { method, samples, levels, seed, objective, observables, conf_level: confLevel, resamples };
      const request = new TextEncoder().encode(
        stringifyJson(Object.fromEntries(Object.entries(fields).filter(([, value]) => value !== void 0)))
      );
      const design = this.api.json("petab_sensitivity_design", [this.handle], [request]);
      const points = design.points;
      const measurements = design.measurements;
      const n = points.length;
      const m = measurements.length;
      const values = new Float64Array(n * (1 + m));
      const began = performance.now();
      const batch = Math.max(1, Math.floor(SENSITIVITY_BATCH / Math.max(1, this.nSimulations)));
      for (let first = 0; first < n; first += batch) {
        this.checkOpen();
        signal?.throwIfAborted();
        const chunk = points.slice(first, first + batch).map((point) => Array.from(point, number));
        const planned = chunk.flatMap((point) => this.requests(point));
        let results;
        try {
          results = await this.engine.simulate(planned, signal);
        } catch (error) {
          signal?.throwIfAborted();
          throw error;
        }
        for (const [k, point] of chunk.entries()) {
          const at = first + k;
          const own = results.slice(k * this.nSimulations, (k + 1) * this.nSimulations);
          const evaluation = this.evaluateSimulations(
            point,
            own.map((result) => ({ result }))
          );
          values[at] = -evaluation.unnormLogPosterior;
          for (const [j, row] of measurements.entries()) values[n + at * m + j] = evaluation.simulated[row];
        }
        onProgress?.({ done: Math.min(n, first + batch), total: n, seconds: (performance.now() - began) / 1e3 });
        await yieldToHost();
      }
      this.checkOpen();
      const bytes = bytesOf([values]);
      return analysisValue(this.api.json("petab_sensitivity_indices", [this.handle], [request, bytes]));
    }
    /**
     * The prediction at a point (the nominal values without one): every experiment simulated on
     * `points` times from its start to its last measured time, the measured times and the times
     * of its changes among them, and every observable of its measurements read off it, the `curves` of `observables` of
     * `createFitPlots`.
     *
     * @param {ArrayLike<number>} [x] the point
     * @param {object} [options]
     * @param {number} [options.points] the times of the grid (200)
     * @param {AbortSignal} [options.signal] aborts the simulations not yet done
     * @returns {Promise<{observable: string, experiment: string|null, simulation: number,
     *   time: Float64Array, values: Float64Array, sigma: Float64Array|null, distribution: string|null}[]>} a curve per observable of the
     *   measurements of every simulation
     * @throws {PetabError} for a simulation which failed
     */
    async predict(x, { points, signal, ...rest } = {}) {
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      this.checkAnalyses();
      const input = { x: this.point(x) };
      if (points !== void 0) input.points = points;
      const planned = this.api.json("petab_predict_requests", [this.handle], [new TextEncoder().encode(JSON.stringify(input))]);
      const results = await this.engine.simulate(planned, signal);
      this.checkOpen();
      const encoded = encodeResults(results);
      const told = new TextEncoder().encode(JSON.stringify({ results: encoded.results }));
      return analysisValue(this.api.json("petab_predict", [this.handle], [told, encoded.bytes]));
    }
    /**
     * Samples the posterior of the problem by Markov chain Monte Carlo (`sample/1`): the samplers
     * of `sbmlsim-mcmc` in `compiler.wasm`, driven ask/tell, whose batches of points the engine
     * of the problem simulates, on the workers of a pool next to each other. The chains sample
     * the space of the fit (`log10` of a parameter of positive bounds) inside the bounds, and the
     * target is the unnormalized log posterior of PEtab, a prior read at the value of its
     * parameter as pyPESTO reads it. A page which simulates as the command line does
     * (`sbmlsim-core petab --sample request.json --browser`) samples its chains to the bit.
     *
     * The method `nuts`, the No-U-Turn sampler, reads the gradient of the log posterior out of
     * the forward sensitivities of the engine: the simulations of its batches (the next leapfrog
     * step of every chain) carry them, a point whose simulations or sensitivities fail is a
     * divergence, and its mass matrix starts at the covariance of the Laplace approximation of
     * the posterior at the first start where it has one. A problem opened with
     * `parameterJacobian` integrates the sensitivities with the analytic `df/dp`.
     *
     * @param {ArrayLike<number>|ArrayLike<number>[]} [x] the start (the nominal values without),
     *   usually the `x` of `fit`, or several starts: one per chain of `adaptiveMetropolis`, one
     *   per chain of a parallel tempering or of `nuts`, the first walkers of an ensemble
     * @param {object} [options]
     * @param {"adaptiveMetropolis"|"parallelTempering"|"adaptiveParallelTempering"|"ensemble"|"nuts"} [options.method]
     *   the sampler (`adaptiveMetropolis`): the adaptive Metropolis algorithm of pyPESTO, its
     *   parallel tempering with fixed or adaptive temperatures, the affine-invariant ensemble
     *   sampler of emcee, or the No-U-Turn sampler, `SAMPLE_METHODS`
     * @param {number} [options.samples] the iterations (1000), each a sample of every chain
     * @param {number|bigint} [options.seed] the seed of the streams of the chains (0)
     * @param {number} [options.zscore] the threshold of the Geweke test of the burn-in (2)
     * @param {number} [options.maxSeconds] the time the sampling may take, measured by the page,
     *   after which it stops with the samples of the iterations it completed
     * @param {{decayConstant?: number, thresholdSample?: number, regFactor?: number,
     *   cov0?: number|number[][], targetAcceptanceRate?: number}} [options.proposal] the adaptive
     *   proposal of the Metropolis chains (0.51, 1, 1e-6, the identity, 0.234), `cov0` in the
     *   space of the sampling
     * @param {{chains?: number, betas?: number[], betaInit?: "betaDecay"|"exponentialDecay",
     *   alpha?: number, maxTemp?: number, exponent?: number, eta?: number, nu?: number,
     *   temperLogPosterior?: boolean}} [options.tempering] the inverse temperatures of a parallel
     *   tempering (4 chains of `betaDecay` of alpha 0.3, `exponentialDecay` of an adaptive one)
     * @param {{walkers?: number, stretch?: number, ball?: number}} [options.ensemble] the walkers of
     *   an ensemble (`2 d + 2`, at least `2 d`), the scale of the stretch move (2) and the half
     *   width of the box around a start they start in, of the width of the bounds (1e-3)
     * @param {{chains?: number, tune?: number, maxDepth?: number, targetAccept?: number,
     *   massMatrix?: "dense"|"diagonal"}} [options.nuts] the No-U-Turn sampler: its chains (4),
     *   the iterations of its adaptation before the samples (500), the depth of the tree of an
     *   iteration (8), the acceptance rate the step size adapts to (0.8) and the mass matrix
     *   (`dense`)
     * @param {(progress: {iterations: number, evaluations: number, seconds: number,
     *   acceptance: Float64Array, x: Float64Array[], logPosterior: Float64Array}) => void} [options.onProgress]
     *   called after the simulations of every batch, with the iterations completed, the
     *   evaluations, and the rate of acceptance, the point (in the space of the sampling) and the
     *   log posterior of every chain before the batch
     * @param {AbortSignal} [options.signal] stops the sampling at its next batch, with the samples
     *   of the iterations it completed
     * @returns {Promise<{method: string, parameters: string[], scales: string[],
     *   lower: Float64Array, upper: Float64Array, chains: {x: Float64Array[], values: Float64Array[],
     *   logPosterior: Float64Array, logPrior: Float64Array, beta: number, acceptance: number}[],
     *   swapRates: Float64Array, iterations: number, evaluations: number, stopped: boolean,
     *   diagnostics: {burnIn: number, burnIns: number[], converged: boolean,
     *   autocorrelation: Float64Array, ess: Float64Array, rhat: Float64Array},
     *   nuts?: {tuned: number, divergences: number[], stepSize: Float64Array, gradients: number[]},
     *   settings: object, seconds: number}>}
     *   the samples of every chain (of a parallel tempering from the posterior up, `beta` 1
     *   first), in the space of the sampling (`x`) and in the units of the model (`values`), a
     *   row per sample, the start first; the rates of the swaps of neighbouring temperatures;
     *   the burn-in of the Geweke test of pyPESTO and the autocorrelation time and effective
     *   sample size of every parameter after it, of the chains of the posterior; of the method
     *   `nuts` what the sampler reports of every chain (`nuts`: the iterations `tuned`, the
     *   `divergences`, the step size at its end and the gradients it evaluated); the settings
     *   with the defaults of the method
     */
    async sample(x, options = {}) {
      const { method, samples, seed, zscore, maxSeconds, proposal, tempering, ensemble, nuts, onProgress, signal, ...rest } = options;
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      this.checkOpen();
      const missing = SAMPLE_EXPORTS.filter((name) => this.api.exports[name] === void 0);
      if (missing.length > 0) {
        throw new Error(`compiler.wasm does not export ${missing.join(", ")}: it is built without the feature petab`);
      }
      if (maxSeconds !== void 0 && !(maxSeconds >= 0)) throw new TypeError("maxSeconds is a number of seconds");
      signal?.throwIfAborted();
      const settings = {};
      if (method !== void 0) {
        if (!SAMPLE_METHODS.includes(method)) throw new TypeError(`method is one of ${SAMPLE_METHODS.join(", ")}`);
        settings.method = snakeCase(method);
      }
      if (samples !== void 0) settings.samples = samples;
      if (seed !== void 0) settings.seed = BigInt(seedDigits(seed, "seed"));
      if (zscore !== void 0) settings.zscore = zscore;
      if (maxSeconds !== void 0) settings.max_seconds = maxSeconds;
      if (proposal !== void 0) settings.proposal = sampleBlock(proposal, "proposal");
      if (tempering !== void 0) settings.tempering = sampleBlock(tempering, "tempering");
      if (ensemble !== void 0) settings.ensemble = sampleBlock(ensemble, "ensemble");
      if (nuts !== void 0) settings.nuts = sampleBlock(nuts, "nuts");
      const several = x !== void 0 && x !== null && x.length > 0 && typeof x[0] !== "number";
      const starts = several ? Array.from(x, (start) => this.point(start)) : [];
      const input = stringifyJson({ x: several ? null : this.point(x), request: { starts, settings } });
      const { sample: id } = this.api.json("petab_sample_open", [this.handle], [new TextEncoder().encode(input)]);
      const began = performance.now();
      let stopped = false;
      try {
        for (; ; ) {
          this.checkOpen();
          const late = maxSeconds !== void 0 && performance.now() - began >= 1e3 * maxSeconds;
          if (!stopped && (signal?.aborted || late)) {
            stopped = true;
            this.api.exports.petab_sample_stop(id);
          }
          const answer = this.api.json("petab_sample_ask", [id], []);
          if (answer.done !== void 0) return sampleValue(answer.done, (performance.now() - began) / 1e3);
          const results = await this.engine.simulate(answer.simulate);
          const encoded = encodeResults(results);
          const told = new TextEncoder().encode(JSON.stringify({ results: encoded.results }));
          const { progress } = this.api.json("petab_sample_tell", [id], [told, encoded.bytes]);
          onProgress?.({
            iterations: progress.iterations,
            evaluations: progress.evaluations,
            seconds: (performance.now() - began) / 1e3,
            acceptance: numbers(progress.acceptance),
            x: progress.x.map(numbers),
            logPosterior: numbers(progress.log_posterior)
          });
          await yieldToHost();
        }
      } finally {
        this.api.exports.petab_sample_close(id);
      }
    }
    /**
     * The prediction bands of an ensemble of points of the estimated parameters: every member
     * predicted as `predict` predicts a point, the members simulated in batches of at most `batch`
     * simulations on the engine of the problem (on the workers of a pool next to each other), and
     * every curve summarized at every time by the Rust of `sbmlsim-petab` in `compiler.wasm`: the
     * `median`, the `mean`, the standard deviation `std` (without a correction of the degrees of
     * freedom), the central `bands` of the `levels` and the `quantiles`. Without `weights` the
     * quantiles are the linear ones of numpy, with them its weighted `inverted_cdf`, and the mean
     * and the standard deviation are weighted. With `noise` every curve carries the same summary of
     * the `observation`, the mixture of the noise models of the members around their values. A
     * member whose simulations fail is left out and reported in `failures`. A page which simulates
     * as the batch does gives the answer of `Executor::predict_ensemble` to the bit. The answer is
     * the input of `predictionBands` of `createFitPlots` as it is.
     *
     * @param {ArrayLike<ArrayLike<number>>} members the members, each the values of the estimated
     *   parameters in the units of the model (the `x` of a fit, a point of a profile, the `values`
     *   of a sample), see `ensembleFromSample`, `ensembleFromProfiles` and `ensembleFromRuns`
     * @param {object} [options]
     * @param {number[]} [options.levels] the levels of the central bands, each in (0, 1)
     *   ([0.68, 0.95])
     * @param {number[]} [options.quantiles] further quantiles, each in [0, 1] (none)
     * @param {ArrayLike<number>} [options.weights] the weight of every member, not negative
     *   (equal weights)
     * @param {boolean} [options.noise] whether every curve carries the bands of the observation
     *   (false)
     * @param {number} [options.points] the times of the grid of an experiment (200)
     * @param {number} [options.batch] the most simulations of one batch (1024)
     * @param {(progress: {done: number, total: number, seconds: number}) => void} [options.onProgress]
     *   called after every batch with the members done
     * @param {AbortSignal} [options.signal] rejects with its reason at the next batch
     * @returns {Promise<{parameters: string[], members: number, failures: {member: number,
     *   message: string}[], weighted: boolean, levels: Float64Array, quantiles: Float64Array,
     *   curves: object[], seconds: number}>} a curve per observable of the measurements of every
     *   simulation with its `observable`, `experiment`, `simulation`, `distribution`, `time` and
     *   the summaries `prediction` and `observation` (`null` without `noise`), each with its
     *   `median`, `mean`, `std`, `bands` (`{level, lower, upper}`) and `quantiles` (a row per
     *   quantile)
     */
    async predictEnsemble(members, options = {}) {
      const { levels, quantiles, weights, noise, points, batch, onProgress, signal, ...rest } = options;
      const unknown = Object.keys(rest);
      if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
      this.checkOpen();
      const missing = ENSEMBLE_EXPORTS.filter((name) => this.api.exports[name] === void 0);
      if (missing.length > 0) {
        throw new Error(`compiler.wasm does not export ${missing.join(", ")}: it is built without the feature petab`);
      }
      if (!members || typeof members.length !== "number") throw new TypeError("the members are a list of points");
      signal?.throwIfAborted();
      const settings = {};
      if (levels !== void 0) settings.levels = Array.from(levels);
      if (quantiles !== void 0) settings.quantiles = Array.from(quantiles);
      if (weights !== void 0 && weights !== null) settings.weights = Array.from(weights);
      if (noise !== void 0) settings.noise = Boolean(noise);
      if (points !== void 0) settings.points = points;
      if (batch !== void 0) settings.batch = batch;
      const request = { members: Array.from(members, (member2) => this.point(member2)), settings };
      const input = new TextEncoder().encode(JSON.stringify(request));
      const { ensemble: id, members: total } = this.api.json("petab_ensemble_open", [this.handle], [input]);
      const began = performance.now();
      try {
        for (; ; ) {
          this.checkOpen();
          signal?.throwIfAborted();
          const answer = this.api.json("petab_ensemble_ask", [id], []);
          if (answer.done !== void 0) return ensembleValue(answer.done, (performance.now() - began) / 1e3);
          let results;
          try {
            results = await this.engine.simulate(answer.simulate, signal);
          } catch (error) {
            signal?.throwIfAborted();
            throw error;
          }
          const encoded = encodeResults(results);
          const told = new TextEncoder().encode(JSON.stringify({ results: encoded.results }));
          const { status, answers } = this.api.call("petab_ensemble_tell", [id], [told, encoded.bytes], 2);
          if (status !== 1) {
            throw new PetabError(new TextDecoder().decode(answers[0]) || "petab_ensemble_tell failed");
          }
          onProgress?.({ done: answer.members[1], total, seconds: (performance.now() - began) / 1e3 });
          await yieldToHost();
        }
      } finally {
        this.api.exports.petab_ensemble_close(id);
      }
    }
    /**
     * Selects a model among candidates which estimate different parameters (`select/1`, since
     * 0.81.0), as petab-select does: the search of `sbmlsim-petab` in `compiler.wasm`, driven
     * ask/tell, which fits every candidate of a step by a multistart and compares them by an
     * information criterion of their best fits. The simulations of every start of every candidate
     * of a step are asked for at once and run on the workers of a pool next to each other. A page
     * selects the model of the command line which simulates as a page does (`sbmlsim-core petab
     * --select request.json --browser`), with its fits to the tolerance of the optimizer.
     *
     * @param {object} options
     * @param {string|{id: string, petab_yaml?: string, parameters: Object<string, number|"estimate"|(number|"estimate")[]>}[]} options.space
     *   the candidates: the text of a table `model_space.tsv` of petab-select, or subspaces, each
     *   with the values of its parameters, numbers they are fixed at or `"estimate"`; every
     *   combination of the values of a subspace is a model, whose id is the id of the subspace
     *   and the index of the value of every parameter (`"M1-010"`)
     * @param {Object<string, PetabProblem>} [options.problems] the problems the subspaces name
     *   (`model_subspace_petab_yaml`, `petab_yaml`) by those names, opened by the same compiler
     *   (since 0.83.0); a subspace of a name which is none of them selects in this problem
     * @param {"forward"|"backward"|"lateral"|"bruteForce"|"famos"} [options.method] the search
     *   (`forward`), `SELECT_METHODS`
     * @param {"AIC"|"AICc"|"BIC"} [options.criterion] the criterion of the comparison (`AIC`)
     * @param {string|object} [options.start] the model a stepwise search starts at: the id of a
     *   model of the space, or a model of petab-select (`{model_subspace_id, parameters,
     *   criteria, ...}`, its YAML as an object, since 0.83.0); without, the models of the fewest
     *   (forward, FAMoS) or most (backward) estimated parameters
     * @param {{criticalParameterSets?: string[][], swapParameterSets?: string[][],
     *   methodScheme?: {previousMethods: string[]|null, nextMethod: string|null}[],
     *   nReattempts?: number, consecutiveLaterals?: boolean}} [options.famos] the settings of
     *   FAMoS (since 0.83.0), the methods of its scheme of `FAMOS_METHODS`
     * @param {boolean} [options.hierarchical] fits every candidate hierarchically (false, since
     *   0.83.0): the offsets, scalings and sigmas the problem marks are solved in closed form, as
     *   `fit` with `hierarchical`
     * @param {number} [options.threshold] how much a step must lower the criterion (0)
     * @param {number} [options.maxModels] the most models a step may fit (1024)
     * @param {number} [options.maxSteps] the most steps of a stepwise search
     * @param {number} [options.starts] the starts of the fit of a candidate (5): its nominal values
     *   and points drawn with `seed` and `sampling`, as the starts of `fit`
     * @param {number|bigint} [options.seed] the seed of the drawn starts (0)
     * @param {"uniform"|"prior"} [options.sampling] how the starts are drawn: uniformly in the
     *   space of the fit (`"uniform"`) or from the priors (`"prior"`)
     * @param {string|object} [options.algorithm] the optimizer and `maxIterations`,
     *   `maxEvaluations`, `gradientTolerance`, `stepTolerance`, `costTolerance`, as the ones of
     *   `fit`
     * @param {(progress: {step: number, method: string, candidates: string[], fitted: number,
     *   simulations: number, seconds: number}) => void} [options.onProgress] called after the
     *   simulations of every ask, with the step in progress, its method, its candidates, the
     *   candidates fitted before it and the simulations run so far
     * @param {AbortSignal} [options.signal] rejects with its reason at the next ask
     * @returns {Promise<object>} the answer of `select/1` in camel case: every candidate fitted in
     *   the order of the search (`id`, `subspace`, `problem`, `step`, `predecessor`, `parameters`,
     *   `estimated`, `innerParameters`, `x`, `objective`, `nEstimated`, `nMeasurements`,
     *   `nPriors`, `criteria` (`AIC`, `AICc`, `BIC`), `runs`, `error`), the `steps` of the search
     *   with their `method`, the `ranking` of the candidates by the criterion with their Akaike
     *   `weight`, the id of the model `selected`, why the search ended (`stop`: `exhausted`,
     *   `noImprovement`, `noCandidates`, `maxSteps`, `maxModels`, `failed`), whether it was
     *   `hierarchical`, the `fit` of the candidates with the tolerances of the problem and
     *   `seconds`
     */
    async select(options = {}) {
      const {
        space,
        method,
        criterion,
        start,
        threshold,
        maxModels,
        maxSteps,
        starts,
        seed,
        sampling,
        famos,
        hierarchical,
        problems = {},
        onProgress,
        signal,
        ...rest
      } = options;
      this.checkOpen();
      const missing = SELECT_EXPORTS.filter((name) => this.api.exports[name] === void 0);
      if (missing.length > 0) {
        throw new Error(`compiler.wasm does not export ${missing.join(", ")}: it is built without the feature fit`);
      }
      if (space === void 0) throw new TypeError("space is the model space, a table or a list of subspaces");
      const request = { space, fit: { optimizer: fitSettings(rest) } };
      if (method !== void 0) {
        if (!SELECT_METHODS.includes(method)) throw new TypeError(`method is one of ${SELECT_METHODS.join(", ")}`);
        request.method = snakeCase(method);
      }
      if (criterion !== void 0) {
        if (!SELECT_CRITERIA.includes(criterion)) throw new TypeError(`criterion is one of ${SELECT_CRITERIA.join(", ")}`);
        request.criterion = criterion;
      }
      if (start !== void 0) {
        if (typeof start !== "string" && (start === null || typeof start !== "object")) {
          throw new TypeError("start is the id of a model of the space or a model of petab-select");
        }
        request.start = start;
      }
      if (famos !== void 0) request.famos = famosRequest(famos);
      if (hierarchical !== void 0) {
        if (typeof hierarchical !== "boolean") throw new TypeError("hierarchical is a boolean");
        request.hierarchical = hierarchical;
      }
      if (problems === null || typeof problems !== "object") throw new TypeError("problems is an object of problems by their names");
      const others = Object.entries(problems);
      for (const [name, other] of others) {
        if (!(other instanceof _PetabProblem) || other.api.exports !== this.api.exports) {
          throw new TypeError(`problems.${name} is no problem of the compiler of this one`);
        }
        other.checkOpen();
      }
      if (threshold !== void 0) request.threshold = threshold;
      if (maxModels !== void 0) request.max_models = maxModels;
      if (maxSteps !== void 0) request.max_steps = maxSteps;
      if (starts !== void 0) request.fit.starts = starts;
      if (seed !== void 0) request.fit.seed = BigInt(seedDigits(seed, "seed"));
      if (sampling !== void 0) {
        if (!START_SAMPLINGS.includes(sampling)) throw new TypeError(`sampling is one of ${START_SAMPLINGS.join(", ")}`);
        request.fit.sampling = sampling;
      }
      signal?.throwIfAborted();
      const named = others.map(([name, other]) => ({ name, handle: other.handle }));
      const input = new TextEncoder().encode(stringifyJson({ request, problems: named }));
      const { select: id } = this.api.json("petab_select_open", [this.handle], [input]);
      const engines = [this.engine, ...others.map(([, other]) => other.engine)];
      const began = performance.now();
      let simulations = 0;
      try {
        for (; ; ) {
          this.checkOpen();
          signal?.throwIfAborted();
          const answer = this.api.json("petab_select_ask", [id], []);
          if (answer.done !== void 0) return selectValue(answer.done, (performance.now() - began) / 1e3);
          let results;
          try {
            results = await simulateOn(engines, answer.simulate, signal);
          } catch (error) {
            signal?.throwIfAborted();
            throw error;
          }
          simulations += results.length;
          const encoded = encodeResults(results);
          const told = new TextEncoder().encode(JSON.stringify({ results: encoded.results }));
          const { status, answers } = this.api.call("petab_select_tell", [id], [told, encoded.bytes], 2);
          if (status !== 1) throw new PetabError(new TextDecoder().decode(answers[0]) || "petab_select_tell failed");
          const { step, method: moved, candidates, fitted } = answer.progress;
          onProgress?.({
            step,
            method: moved === null ? null : camel(moved),
            candidates,
            fitted,
            simulations,
            seconds: (performance.now() - began) / 1e3
          });
          await yieldToHost();
        }
      } finally {
        this.api.exports.petab_select_close(id);
      }
    }
    /** Drops the problem, its plan in `compiler.wasm` and its models in the engine. */
    close() {
      if (this.closed) return;
      this.closed = true;
      this.api.exports.petab_close(this.handle);
      this.engine.close();
    }
  };
  async function simulateOn(engines, simulate, signal) {
    if (engines.length === 1) return engines[0].simulate(simulate, signal);
    const groups = engines.map(() => []);
    simulate.forEach((simulation, k) => groups[simulation.problem ?? 0].push(k));
    const parts = await Promise.all(
      groups.map(
        (indices, p) => indices.length === 0 ? [] : engines[p].simulate(
          indices.map((k) => ({ model: simulate[k].model, request: simulate[k].request })),
          signal
        )
      )
    );
    const results = new Array(simulate.length);
    groups.forEach((indices, p) => indices.forEach((k, j) => results[k] = parts[p][j]));
    return results;
  }
  function famosRequest(famos) {
    if (famos === null || typeof famos !== "object" || Array.isArray(famos)) throw new TypeError("famos is an object");
    const { criticalParameterSets, swapParameterSets, methodScheme, nReattempts, consecutiveLaterals, ...unknown } = famos;
    const extra = Object.keys(unknown);
    if (extra.length > 0) throw new TypeError(`famos has no option ${extra.join(", ")}`);
    const method = (name) => {
      if (name === null) return null;
      if (!FAMOS_METHODS.includes(name)) throw new TypeError(`a method of famos.methodScheme is one of ${FAMOS_METHODS.join(", ")} or null`);
      return snakeCase(name);
    };
    const out = {};
    if (criticalParameterSets !== void 0) out.critical_parameter_sets = criticalParameterSets;
    if (swapParameterSets !== void 0) out.swap_parameter_sets = swapParameterSets;
    if (methodScheme !== void 0) {
      if (!Array.isArray(methodScheme)) throw new TypeError("famos.methodScheme is a list of rules");
      out.method_scheme = methodScheme.map(({ previousMethods, nextMethod }) => ({
        previous_methods: previousMethods === null ? null : previousMethods.map(method),
        next_method: method(nextMethod)
      }));
    }
    if (nReattempts !== void 0) out.n_reattempts = nReattempts;
    if (consecutiveLaterals !== void 0) out.consecutive_laterals = consecutiveLaterals;
    return out;
  }
  function snakeCase(name) {
    return name.replace(/[A-Z]/g, (letter) => `_${letter.toLowerCase()}`);
  }
  function camelCase(name) {
    return name.replace(/_([a-z])/g, (_, letter) => letter.toUpperCase());
  }
  function fitAlgorithm(algorithm) {
    const names = Object.keys(FIT_METHODS).map(camelCase);
    const known = `algorithm is one of ${names.join(", ")}, or a block of one of them with its options`;
    let name = algorithm;
    let options = {};
    if (typeof algorithm !== "string") {
      const keys = algorithm !== null && typeof algorithm === "object" ? Object.keys(algorithm) : [];
      if (keys.length !== 1) throw new TypeError(known);
      [name] = keys;
      options = algorithm[name] ?? {};
      if (typeof options !== "object" || Array.isArray(options)) {
        throw new TypeError(`the options of the algorithm ${name} are an object`);
      }
    }
    const method = FIT_METHODS[snakeCase(name)];
    if (method === void 0 || camelCase(snakeCase(name)) !== name) throw new TypeError(known);
    const block = {};
    for (const [key, value] of Object.entries(options)) {
      const field = snakeCase(key);
      if (!method.options.includes(field) || camelCase(field) !== key) {
        const own = method.options.map(camelCase);
        throw new TypeError(
          `the algorithm ${name} has no option ${key}; its options are ${own.length > 0 ? own.join(", ") : "none"}`
        );
      }
      block[field] = value;
    }
    return Object.keys(block).length > 0 ? { [snakeCase(name)]: block } : snakeCase(name);
  }
  function sampleBlock(options, name) {
    if (options === null || typeof options !== "object" || Array.isArray(options)) {
      throw new TypeError(`${name} is an object of its options`);
    }
    const block = {};
    for (const [key, value] of Object.entries(options)) {
      if (value === void 0) continue;
      if (key === "betaInit") block.beta_init = snakeCase(value);
      else if (key === "cov0" && typeof value !== "number") block.cov0 = Array.from(value, (row) => Array.from(row));
      else if (key === "betas") block.betas = Array.from(value);
      else if (key === "massMatrix") block.mass_matrix = snakeCase(value);
      else block[snakeCase(key)] = value;
    }
    return block;
  }
  function sampleSettingsValue(value) {
    if (Array.isArray(value) || value === null || typeof value !== "object") return value;
    return Object.fromEntries(
      Object.entries(value).map(([key, item]) => [
        camel(key),
        key === "method" || key === "beta_init" || key === "mass_matrix" ? camel(item) : sampleSettingsValue(item)
      ])
    );
  }
  function sampleValue(done, seconds) {
    const diagnostics = done.diagnostics;
    const nuts = done.nuts === void 0 || done.nuts === null ? {} : {
      nuts: {
        tuned: done.nuts.tuned,
        divergences: done.nuts.divergences,
        stepSize: numbers(done.nuts.step_size),
        gradients: done.nuts.gradients
      }
    };
    return {
      method: camel(done.method),
      parameters: done.parameters,
      scales: done.scales,
      lower: numbers(done.lower),
      upper: numbers(done.upper),
      chains: done.chains.map((chain, k) => ({
        x: chain.x.map(numbers),
        values: done.values[k].map(numbers),
        logPosterior: numbers(chain.log_posterior),
        logPrior: numbers(chain.log_prior),
        beta: number(chain.beta),
        acceptance: number(chain.acceptance)
      })),
      swapRates: numbers(done.swap_rates),
      iterations: done.iterations,
      evaluations: done.evaluations,
      stopped: done.stopped,
      diagnostics: {
        burnIn: diagnostics.burn_in,
        burnIns: diagnostics.burn_ins,
        converged: diagnostics.converged,
        autocorrelation: numbers(diagnostics.autocorrelation),
        ess: numbers(diagnostics.ess),
        // a store of an engine before the diagnostic has none
        rhat: numbers(diagnostics.rhat ?? [])
      },
      ...nuts,
      settings: sampleSettingsValue(done.settings),
      seconds
    };
  }
  function summaryValue(summary) {
    if (summary === null || summary === void 0) return null;
    return {
      median: numbers(summary.median),
      mean: numbers(summary.mean),
      std: numbers(summary.std),
      bands: summary.bands.map((band) => ({
        level: number(band.level),
        lower: numbers(band.lower),
        upper: numbers(band.upper)
      })),
      quantiles: summary.quantiles.map(numbers)
    };
  }
  function ensembleValue(done, seconds) {
    return {
      parameters: done.parameters,
      members: done.members,
      failures: done.failures.map(([member2, message]) => ({ member: member2, message })),
      weighted: done.weighted,
      levels: numbers(done.levels),
      quantiles: numbers(done.quantiles),
      curves: done.curves.map((curve) => ({
        observable: curve.observable,
        experiment: curve.experiment,
        simulation: curve.simulation,
        distribution: curve.distribution,
        time: numbers(curve.time),
        prediction: summaryValue(curve.prediction),
        observation: summaryValue(curve.observation)
      })),
      seconds
    };
  }
  function fitSettingsValue(value) {
    if (typeof value === "string") return camelCase(value);
    if (Array.isArray(value) || value === null || typeof value !== "object") return value;
    return Object.fromEntries(Object.entries(value).map(([key, item]) => [camelCase(key), fitSettingsValue(item)]));
  }
  function selectValue(done, seconds) {
    const criteria = (values) => ({ AIC: number(values.AIC), AICc: number(values.AICc), BIC: number(values.BIC) });
    return {
      method: camel(done.method),
      criterion: done.criterion,
      threshold: number(done.threshold),
      hierarchical: done.hierarchical ?? false,
      candidates: done.candidates.map((candidate) => ({
        id: candidate.id,
        subspace: candidate.subspace,
        problem: candidate.problem ?? null,
        step: candidate.step,
        predecessor: candidate.predecessor,
        parameters: candidate.parameters,
        estimated: candidate.estimated,
        innerParameters: candidate.inner_parameters ?? [],
        x: numbers(candidate.x),
        objective: number(candidate.objective),
        nEstimated: candidate.n_estimated,
        nMeasurements: candidate.n_measurements,
        nPriors: candidate.n_priors,
        criteria: criteria(candidate.criteria),
        runs: candidate.runs.map((run) => ({
          start: run.start,
          objective: number(run.objective),
          status: run.status,
          iterations: run.iterations,
          evaluations: run.evaluations,
          x: numbers(run.x),
          error: run.error
        })),
        error: candidate.error
      })),
      steps: done.steps.map((step) => ({ ...step, method: step.method == null ? null : camel(step.method) })),
      ranking: done.ranking.map(({ id, criterion, delta, weight }) => ({
        id,
        criterion: number(criterion),
        delta: number(delta),
        weight: number(weight)
      })),
      selected: done.selected,
      stop: camel(done.stop),
      fit: {
        starts: done.fit.starts,
        seed: done.fit.seed,
        sampling: done.fit.sampling,
        optimizer: fitSettingsValue(done.fit.optimizer)
      },
      seconds
    };
  }
  var TABLE_KINDS = ["conditions", "experiments", "observables", "measurements", "parameters", "mappings"];
  function tablesOf(tables) {
    const out = { yaml: tables.yaml };
    for (const kind of TABLE_KINDS) {
      const { columns, rows } = tables[kind];
      out[kind] = {
        columns,
        rows: rows.map((cells) => Object.fromEntries(columns.map((column, k) => [column, cells[k]])))
      };
    }
    return out;
  }
  function fitSettings({
    algorithm,
    maxIterations,
    maxEvaluations,
    gradientTolerance,
    stepTolerance,
    costTolerance,
    hessian,
    subproblem,
    ...rest
  }) {
    const unknown = Object.keys(rest);
    if (unknown.length > 0) throw new TypeError(`unknown options ${unknown.join(", ")}`);
    const settings = {};
    if (algorithm !== void 0) settings.algorithm = fitAlgorithm(algorithm);
    if (hessian !== void 0) {
      if (hessian !== "gaussNewton" && hessian !== "bfgs") {
        throw new TypeError(`hessian is "gaussNewton" or "bfgs", not ${JSON.stringify(hessian)}`);
      }
      settings.hessian = snakeCase(hessian);
    }
    if (subproblem !== void 0) {
      if (subproblem !== "exact" && subproblem !== "twoDimensional") {
        throw new TypeError(`subproblem is "exact" or "twoDimensional", not ${JSON.stringify(subproblem)}`);
      }
      settings.subproblem = snakeCase(subproblem);
    }
    if (maxIterations !== void 0) settings.max_iterations = maxIterations;
    if (maxEvaluations !== void 0) settings.max_evaluations = maxEvaluations;
    if (gradientTolerance !== void 0) settings.gradient_tolerance = gradientTolerance;
    if (stepTolerance !== void 0) settings.step_tolerance = stepTolerance;
    if (costTolerance !== void 0) settings.cost_tolerance = costTolerance;
    return settings;
  }
  var NUMERIC = /* @__PURE__ */ new Set([
    "threshold",
    "minimum",
    "level",
    "x",
    "values",
    "objectives",
    "paths",
    "value",
    "objective",
    "lower",
    "upper",
    "interval",
    "information",
    "spectrum",
    "condition",
    "covariance",
    "standard_errors",
    "correlation",
    "intervals",
    "step",
    "times",
    "time",
    "S1",
    "ST",
    "S1_conf",
    "ST_conf",
    "S1_sd",
    "ST_sd",
    "mu",
    "mu_star",
    "sigma",
    "mu_star_conf"
  ]);
  function numeric(value) {
    if (value === null) return null;
    if (!Array.isArray(value)) return number(value);
    if (value.some((item) => Array.isArray(item))) return value.map(numeric);
    if (value.includes(null)) return value.map((item) => item === null ? null : number(item));
    return numbers(value);
  }
  function analysisValue(value) {
    if (Array.isArray(value)) return value.map(analysisValue);
    if (value === null || typeof value !== "object") return value;
    return Object.fromEntries(
      Object.entries(value).map(([key, item]) => [camel(key), NUMERIC.has(key) ? numeric(item) : analysisValue(item)])
    );
  }
  function yieldToHost() {
    if (pendingMacrotask !== null) return pendingMacrotask;
    const now = performance.now();
    if (typeof globalThis.scheduler?.yield === "function" && now - lastMacrotask < MACROTASK_MS) {
      return globalThis.scheduler.yield();
    }
    lastMacrotask = now;
    pendingMacrotask = macrotask().finally(() => {
      pendingMacrotask = null;
    });
    return pendingMacrotask;
  }
  function macrotask() {
    if (typeof globalThis.setImmediate === "function") {
      return new Promise((resolve) => globalThis.setImmediate(resolve));
    }
    if (typeof globalThis.MessageChannel === "function") {
      return new Promise((resolve) => {
        const { port1, port2 } = new MessageChannel();
        port1.onmessage = () => {
          port1.close();
          resolve();
        };
        port2.postMessage(null);
      });
    }
    return new Promise((resolve) => setTimeout(resolve, 0));
  }
  var MACROTASK_MS = 50;
  var lastMacrotask = 0;
  var pendingMacrotask = null;
  var RuntimeEngine = class {
    constructor(runtime, compiled) {
      this.runtime = runtime;
      this.compiled = compiled;
      this.instances = [];
    }
    async open() {
      for (const { wasm, description } of this.compiled) {
        this.instances.push(await this.runtime.instantiate(wasm, description));
      }
    }
    async simulate(planned, signal) {
      const results = [];
      for (const { model, request } of planned) {
        signal?.throwIfAborted();
        let instance = this.instances[model];
        if (instance.trapped) {
          const { wasm, description } = this.compiled[model];
          instance = await this.runtime.instantiate(wasm, description);
          this.instances[model] = instance;
        }
        try {
          results.push(instance.simulate(request));
        } catch (error) {
          if (!isFailure(error)) throw error;
          results.push({ error: error.message, kind: error.kind });
        }
      }
      return results;
    }
    close() {
      this.instances = [];
    }
  };
  var PoolEngine = class {
    constructor(pool, compiled) {
      this.pool = pool;
      this.compiled = compiled;
      const id = nextPoolKey;
      nextPoolKey += 1;
      this.keys = compiled.map((_, k) => `petab-${id}-${k}`);
    }
    async open() {
      for (const [k, { wasm, description }] of this.compiled.entries()) {
        await this.pool.addModel(this.keys[k], wasm, description);
      }
    }
    async simulate(planned, signal) {
      const slots = simulationSlots(this.pool, POOL_WINDOW);
      return Promise.all(
        planned.map(
          ({ model, request }) => slots.run(async () => {
            try {
              return await this.pool.simulate(this.keys[model], request, { signal });
            } catch (error) {
              if (!isFailure(error)) throw error;
              return { error: error.message, kind: error.kind };
            }
          }, signal)
        )
      );
    }
    close() {
      for (const key of this.keys) {
        try {
          this.pool.removeModel(key);
        } catch {
        }
      }
    }
  };
  async function openPetab({ compiler, runtime, pool, files, yaml, options = {} }) {
    const api = new Interface(compiler);
    if (runtime === void 0 === (pool === void 0)) {
      throw new TypeError("openPetab simulates with a runtime or a pool, one of them");
    }
    if (!files || typeof files !== "object") throw new TypeError("openPetab needs the files");
    const entries = files instanceof Map ? [...files.entries()] : Object.entries(files);
    const texts = /* @__PURE__ */ Object.create(null);
    const binary = [];
    const chunks = [];
    let length = 0;
    for (const [name2, content] of entries) {
      if (/\.h(?:df)?5$/i.test(name2) && (content instanceof ArrayBuffer || ArrayBuffer.isView(content))) {
        const bytes = content instanceof ArrayBuffer ? new Uint8Array(content) : new Uint8Array(content.buffer, content.byteOffset, content.byteLength);
        binary.push([name2, bytes.length]);
        chunks.push(bytes);
        length += bytes.length;
      } else {
        texts[name2] = fileText(name2, content);
      }
    }
    const optionsText = openOptions(options);
    const name = JSON.stringify(yamlName(entries.map(([name2]) => name2), yaml));
    const tail = binary.length ? `,"binary":${JSON.stringify(binary)}` : "";
    const header = new TextEncoder().encode(`{"yaml":${name},"files":${JSON.stringify(texts)},"options":${optionsText}${tail}}`);
    let request = header;
    if (binary.length) {
      request = new Uint8Array(header.length + 1 + length);
      request.set(header);
      let offset = header.length + 1;
      for (const chunk of chunks) {
        request.set(chunk, offset);
        offset += chunk.length;
      }
    }
    const summary = api.json("petab_open", [], [request]);
    const compiled = [];
    try {
      for (let k = 0; k < summary.models.length; k += 1) {
        const { status, answers } = api.call("petab_model", [summary.handle, k], [], 4);
        const text2 = new TextDecoder().decode(answers[0]);
        if (status !== 1) throw new PetabError(text2 || `the model ${summary.models[k]} does not compile`);
        compiled.push({ wasm: answers[1], description: JSON.parse(text2) });
      }
      const engine = runtime !== void 0 ? new RuntimeEngine(runtime, compiled) : new PoolEngine(pool, compiled);
      try {
        await engine.open();
      } catch (error) {
        engine.close();
        throw error;
      }
      return new PetabProblem(api, summary, engine);
    } catch (error) {
      api.exports.petab_close(summary.handle);
      throw error;
    }
  }

  // results.mjs
  var RESULTS_CONTRACT = "results/1";
  var RESULT_KINDS = Object.freeze(["fit", "profile", "sample", "ensemble", "select"]);
  var SAMPLE_CONTRACT = "sample/1";
  var F64 = "f64";
  var ResultsError = class extends Error {
    constructor(message) {
      super(message);
      this.name = "ResultsError";
    }
  };
  var ALPHABET = new TextEncoder().encode("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/");
  function base64Of(bytes) {
    if (typeof bytes.toBase64 === "function") return bytes.toBase64();
    const out = new Uint8Array(4 * Math.ceil(bytes.length / 3));
    let at = 0;
    let i = 0;
    for (; i + 2 < bytes.length; i += 3) {
      const word = bytes[i] << 16 | bytes[i + 1] << 8 | bytes[i + 2];
      out[at++] = ALPHABET[word >>> 18];
      out[at++] = ALPHABET[word >>> 12 & 63];
      out[at++] = ALPHABET[word >>> 6 & 63];
      out[at++] = ALPHABET[word & 63];
    }
    if (i < bytes.length) {
      const two = i + 1 < bytes.length;
      const word = bytes[i] << 16 | (two ? bytes[i + 1] << 8 : 0);
      out[at++] = ALPHABET[word >>> 18];
      out[at++] = ALPHABET[word >>> 12 & 63];
      out[at++] = two ? ALPHABET[word >>> 6 & 63] : 61;
      out[at++] = 61;
    }
    return new TextDecoder().decode(out);
  }
  function bytesOfDoubles(values) {
    if (LITTLE_ENDIAN) return new Uint8Array(values.buffer, values.byteOffset, values.byteLength);
    const bytes = new Uint8Array(8 * values.length);
    const view = new DataView(bytes.buffer);
    for (let k = 0; k < values.length; k += 1) view.setFloat64(8 * k, values[k], true);
    return bytes;
  }
  function columnOf(values, shape) {
    const column = { [F64]: base64Of(bytesOfDoubles(values)) };
    if (shape.length !== 1) column.shape = shape;
    return column;
  }
  function shapeOf(value, parts) {
    if (value instanceof Float64Array) {
      parts.push(value);
      return [value.length];
    }
    if (!Array.isArray(value) || value.length === 0) return null;
    const mark = parts.length;
    let shape = null;
    for (const item of value) {
      const inner = shapeOf(item, parts);
      if (inner === null || shape !== null && (inner.length !== shape.length || inner.some((n, k) => n !== shape[k]))) {
        parts.length = mark;
        return null;
      }
      shape = inner;
    }
    return [value.length, ...shape];
  }
  function doublesOf2(value) {
    const parts = [];
    const shape = shapeOf(value, parts);
    return shape === null ? null : { parts, shape };
  }
  function encode(value) {
    if (value === void 0 || value === null) return null;
    if (typeof value === "number") return Number.isFinite(value) ? value : columnOf(Float64Array.of(value), []);
    if (typeof value !== "object") return value;
    const doubles2 = doublesOf2(value);
    if (doubles2 !== null) {
      const all = new Float64Array(doubles2.parts.reduce((sum, part) => sum + part.length, 0));
      let at = 0;
      for (const part of doubles2.parts) {
        all.set(part, at);
        at += part.length;
      }
      return columnOf(all, doubles2.shape);
    }
    if (ArrayBuffer.isView(value)) return Array.from(value, encode);
    if (Array.isArray(value)) return value.map(encode);
    return Object.fromEntries(
      Object.entries(value).filter(([, item]) => item !== void 0).map(([key, item]) => [key, encode(item)])
    );
  }
  function doublesOfBase64(text2) {
    let binary;
    try {
      binary = atob(text2);
    } catch {
      throw new ResultsError("`f64` is no base64 of doubles");
    }
    if (binary.length % 8 !== 0) {
      throw new ResultsError(`\`f64\` holds ${binary.length} bytes, which are no whole doubles of 8 bytes`);
    }
    const bytes = new Uint8Array(binary.length);
    for (let i = 0; i < binary.length; i += 1) bytes[i] = binary.charCodeAt(i);
    if (LITTLE_ENDIAN) return new Float64Array(bytes.buffer);
    const view = new DataView(bytes.buffer);
    return Float64Array.from({ length: bytes.length / 8 }, (_, k) => view.getFloat64(8 * k, true));
  }
  function decode2(value, plain) {
    if (value === null || typeof value !== "object") return value;
    if (Array.isArray(value)) return value.map((item) => decode2(item, plain));
    if (!Object.hasOwn(value, F64)) {
      return Object.fromEntries(Object.entries(value).map(([key, item]) => [key, decode2(item, plain)]));
    }
    const { [F64]: text2, shape, ...rest } = value;
    const unknown = Object.keys(rest);
    if (unknown.length > 0) throw new ResultsError(`an array of doubles has no field ${unknown[0]}`);
    if (typeof text2 !== "string") throw new ResultsError("`f64` holds no text of base64");
    const doubles2 = doublesOfBase64(text2);
    const sizes = shape ?? [doubles2.length];
    if (!Array.isArray(sizes) || sizes.some((n) => !Number.isSafeInteger(n) || n < 0)) {
      throw new ResultsError(`the shape ${JSON.stringify(shape)} is no list of sizes`);
    }
    const size = sizes.reduce((product2, n) => product2 * n, 1);
    if (size !== doubles2.length) {
      throw new ResultsError(`the shape [${sizes.join(", ")}] holds ${size} doubles, \`f64\` ${doubles2.length}`);
    }
    if (sizes.length === 0) return doubles2[0];
    const nest = (from, dims) => {
      if (dims.length === 1) {
        const row = doubles2.subarray(from, from + dims[0]);
        return plain ? Array.from(row) : row;
      }
      const stride = dims.slice(1).reduce((product2, n) => product2 * n, 1);
      return Array.from({ length: dims[0] }, (_, k) => nest(from + k * stride, dims.slice(1)));
    };
    return nest(0, sizes);
  }
  function snake2(name) {
    return name.replace(/[A-Z]/g, (letter) => `_${letter.toLowerCase()}`);
  }
  function snakeValue(value, names = /* @__PURE__ */ new Set()) {
    if (Array.isArray(value)) return value.map((item) => snakeValue(item, names));
    if (value === null || typeof value !== "object" || ArrayBuffer.isView(value)) return value;
    return Object.fromEntries(
      Object.entries(value).map(([key, item]) => [
        snake2(key),
        names.has(key) && typeof item === "string" ? snake2(item) : snakeValue(item, names)
      ])
    );
  }
  function doubles(values) {
    return values instanceof Float64Array ? values : Float64Array.from(values);
  }
  function storedRun(run) {
    return {
      start: doubles(run.start),
      x: doubles(run.x),
      objective: run.objective,
      cost: run.cost,
      status: run.status,
      polish_status: run.polishStatus ?? null,
      iterations: run.iterations,
      evaluations: run.evaluations,
      jacobians: run.jacobians,
      seconds: run.seconds,
      simulations: run.simulations,
      offset: run.offset,
      trace: doubles(run.trace),
      error: run.error ?? null
    };
  }
  function runValue(run) {
    const value = {
      x: Float64Array.from(run.x),
      objective: run.objective,
      cost: run.cost,
      iterations: run.iterations,
      evaluations: run.evaluations,
      jacobians: run.jacobians,
      status: run.status,
      polishStatus: run.polish_status ?? null,
      start: Float64Array.from(run.start),
      trace: Float64Array.from(run.trace),
      error: run.error ?? null
    };
    for (const key of ["offset", "simulations", "seconds"]) {
      if (run[key] !== void 0 && run[key] !== null) value[key] = run[key];
    }
    return value;
  }
  function storedSample(sample) {
    const { diagnostics } = sample;
    return {
      contract: SAMPLE_CONTRACT,
      parameters: sample.parameters,
      scales: sample.scales,
      lower: doubles(sample.lower),
      upper: doubles(sample.upper),
      method: snake2(sample.method),
      chains: sample.chains.map((chain) => ({
        x: chain.x.map(doubles),
        log_posterior: doubles(chain.logPosterior),
        log_prior: doubles(chain.logPrior),
        beta: chain.beta,
        acceptance: chain.acceptance
      })),
      swap_rates: doubles(sample.swapRates),
      iterations: sample.iterations,
      evaluations: sample.evaluations,
      stopped: sample.stopped,
      diagnostics: {
        burn_in: diagnostics.burnIn,
        burn_ins: diagnostics.burnIns,
        converged: diagnostics.converged,
        autocorrelation: doubles(diagnostics.autocorrelation),
        ess: doubles(diagnostics.ess),
        rhat: doubles(diagnostics.rhat ?? [])
      },
      // what the No-U-Turn sampler reports of its chains, which only its answers have
      ...sample.nuts ? {
        nuts: {
          tuned: sample.nuts.tuned,
          divergences: sample.nuts.divergences,
          step_size: doubles(sample.nuts.stepSize),
          gradients: sample.nuts.gradients
        }
      } : {},
      values: sample.chains.map((chain) => chain.values.map(doubles)),
      settings: snakeValue(sample.settings, /* @__PURE__ */ new Set(["method", "betaInit", "massMatrix"])),
      seconds: sample.seconds
    };
  }
  function storedSelect(answer) {
    return {
      method: snake2(answer.method),
      criterion: answer.criterion,
      threshold: answer.threshold,
      hierarchical: answer.hierarchical ?? false,
      candidates: answer.candidates.map((candidate) => ({
        id: candidate.id,
        subspace: candidate.subspace,
        problem: candidate.problem ?? null,
        step: candidate.step,
        predecessor: candidate.predecessor,
        parameters: candidate.parameters,
        estimated: [...candidate.estimated],
        inner_parameters: [...candidate.innerParameters ?? []],
        x: doubles(candidate.x),
        objective: candidate.objective,
        n_estimated: candidate.nEstimated,
        n_measurements: candidate.nMeasurements,
        n_priors: candidate.nPriors,
        criteria: { ...candidate.criteria },
        runs: candidate.runs.map((run) => ({
          start: run.start,
          objective: run.objective,
          status: run.status,
          iterations: run.iterations,
          evaluations: run.evaluations,
          x: doubles(run.x),
          error: run.error
        })),
        error: candidate.error
      })),
      steps: answer.steps.map((step) => ({ ...step, method: step.method == null ? null : snake2(step.method) })),
      ranking: answer.ranking.map(({ id, criterion, delta, weight }) => ({ id, criterion, delta, weight })),
      selected: answer.selected,
      stop: snake2(answer.stop),
      fit: {
        starts: answer.fit.starts,
        seed: answer.fit.seed,
        sampling: answer.fit.sampling,
        optimizer: snakeValue(answer.fit.optimizer, /* @__PURE__ */ new Set(["algorithm"]))
      },
      seconds: answer.seconds
    };
  }
  function storedValue(kind, value) {
    switch (kind) {
      case "fit": {
        const stored = { runs: value.runs.map(storedRun), seconds: value.seconds };
        const inner = value.innerParameters ?? value.runs[0]?.innerParameters ?? [];
        if (inner.length > 0) stored.inner_parameters = [...inner];
        return stored;
      }
      case "profile":
        return snakeValue(value);
      case "sample":
        return storedSample(value);
      case "ensemble":
        return { ...value, failures: value.failures.map(({ member: member2, message }) => [member2, message]) };
      case "select":
        return storedSelect(value);
      default:
        return value;
    }
  }
  function answerOf(kind, stored) {
    switch (kind) {
      case "fit": {
        const value = decode2(stored, true);
        const inner = value.inner_parameters ?? [];
        const runs = value.runs.map((run) => ({ ...runValue(run), innerParameters: [...inner] }));
        const best = runs.reduce((a, b) => b.objective < a.objective || Number.isNaN(a.objective) ? b : a);
        return { ...best, seconds: value.seconds, runs };
      }
      case "profile":
        return analysisValue(decode2(stored, true));
      case "sample": {
        const value = decode2(stored, true);
        return sampleValue(value, value.seconds);
      }
      case "ensemble": {
        const value = decode2(stored, true);
        return ensembleValue(value, value.seconds ?? null);
      }
      case "select": {
        const value = decode2(stored, true);
        return selectValue(value, value.seconds);
      }
      default:
        return decode2(stored, false);
    }
  }
  function identityOf(problem) {
    const identity = problem?.identity ?? problem;
    if (identity === null || typeof identity !== "object" || typeof identity.digest !== "string" || typeof identity.engine !== "string" || !Array.isArray(identity.parameters)) {
      throw new TypeError("problem is a problem of openPetab or its identity {digest, engine, parameters}");
    }
    return { digest: identity.digest, engine: identity.engine, parameters: [...identity.parameters] };
  }
  function saveResults({ problem, entries = [] } = {}) {
    const identity = identityOf(problem);
    if (!Array.isArray(entries)) throw new TypeError("entries is a list of {kind, name, value}");
    const stored = entries.map(({ kind, name, value }, k) => {
      if (typeof kind !== "string" || kind === "") throw new TypeError(`the entry ${k} has no kind`);
      const entry = { kind };
      if (name !== void 0 && name !== null) entry.name = String(name);
      entry.value = encode(storedValue(kind, value));
      return entry;
    });
    return stringifyJson({ contract: RESULTS_CONTRACT, problem: identity, entries: stored });
  }
  function loadResults(text2, { problem, check = true } = {}) {
    let document;
    try {
      document = parseJson(text2);
    } catch (error) {
      throw new ResultsError(`${RESULTS_CONTRACT}: the store is no JSON: ${error.message}`);
    }
    if (document === null || typeof document !== "object" || Array.isArray(document)) {
      throw new ResultsError(`${RESULTS_CONTRACT}: the store is no object`);
    }
    if (document.contract !== RESULTS_CONTRACT) {
      throw new ResultsError(
        document.contract === void 0 ? `${RESULTS_CONTRACT}: the store has no contract` : `${RESULTS_CONTRACT}: the contract ${JSON.stringify(document.contract)} is not ${RESULTS_CONTRACT}`
      );
    }
    const stored = identityOf(document.problem);
    const warnings = [];
    if (problem !== void 0 && problem !== null) {
      const identity = identityOf(problem);
      if (check && stored.digest !== identity.digest) {
        throw new ResultsError(
          `${RESULTS_CONTRACT}: the store holds the results of the problem ${stored.digest}, not of this one, ${identity.digest}`
        );
      }
      if (check && stored.parameters.join("\0") !== identity.parameters.join("\0")) {
        throw new ResultsError(
          `${RESULTS_CONTRACT}: the store estimates the parameters ${stored.parameters.join(", ")}, the problem ${identity.parameters.join(", ")}`
        );
      }
      if (stored.engine !== identity.engine) {
        warnings.push(`the results are of the engine ${stored.engine}, this one is ${identity.engine}`);
      }
    }
    if (!Array.isArray(document.entries)) throw new ResultsError(`${RESULTS_CONTRACT}: the store has no entries`);
    const entries = document.entries.map(({ kind, name, value }, k) => {
      if (typeof kind !== "string") throw new ResultsError(`${RESULTS_CONTRACT}: the entry ${k} has no kind`);
      try {
        return { kind, name: name ?? null, value: answerOf(kind, value) };
      } catch (error) {
        if (error instanceof ResultsError) throw new ResultsError(`${RESULTS_CONTRACT}: entries[${k}]: ${error.message}`);
        throw new ResultsError(`${RESULTS_CONTRACT}: entries[${k}] is no answer of ${kind}: ${error.message}`);
      }
    });
    return { contract: RESULTS_CONTRACT, problem: stored, entries, warnings };
  }

  // stats.mjs
  var StatsError = class extends Error {
    /**
     * @param {string} kind the class of the exception of python: `ValueError`, `OverflowError`,
     *   `ZeroDivisionError` or `IndexError`
     * @param {string} message the message of python
     */
    constructor(kind, message) {
      super(message);
      this.name = "StatsError";
      this.kind = kind;
    }
  };
  var STATS_KINDS = {
    /** booleans of any shape, `np.asarray(values, dtype=bool)`: a number is true unless 0 */
    booleans: (request, value, what) => request.doubles(value, what),
    /** a name (a scale, a design, a side): python refuses another value with its message */
    name: (request, value) => value,
    /** the names of the scales of the parameters */
    names: (request, value, what) => Array.from(iterable(request, value, what)),
    /** texts, the targets of a covariance, each as `String` writes it (`str` of python) */
    strings: (request, value, what) => Array.from(iterable(request, value, what), String),
    /** the pids of a precision, which its error names */
    pids: (request, value, what) => Array.from(iterable(request, value, what)),
    /** a marginal of a covariance, `[family, mean, sd]` */
    marginal: (request, value, what) => {
      const items = Array.from(iterable(request, value, what));
      if (items.length !== 3 || typeof items[0] !== "string") {
        throw new TypeError(`${request.name}(): ${what} is [family, mean, sd]`);
      }
      return [items[0], request.number(items[1], `the mean of ${what}`), request.number(items[2], `the sd of ${what}`)];
    },
    /** the units of the targets of a covariance, of which the validation counts the items */
    count: (request, value, what) => String(Array.from(iterable(request, value, what)).length)
  };
  function iterable(request, value, what) {
    if (value === null || value === void 0 || typeof value === "string" || typeof value[Symbol.iterator] !== "function") {
      throw new TypeError(`${request.name}(): ${what} is an array, not ${typeof value === "string" ? "a string" : String(value)}`);
    }
    return value;
  }
  var FUNCTIONS = {
    sse: [["residuals:array"]],
    mse: [["residuals:array"]],
    rmse_from_mse: [["mse:number"]],
    aic_from_mse: [["mse:number", "n:integer", "k:integer"]],
    bic_from_mse: [["mse:number", "n:integer", "k:integer"]],
    r_squared: [["y_observed:array", "y_predicted:array"]],
    fold_counts: [["y_observed:array", "y_predicted:array"], { fold: "number" }],
    fold_accepted: [["y_observed:array", "y_predicted:array"], { fold: "number" }],
    sd_accepted: [["y_observed:array", "y_predicted:array", "y_sd:array"], { k: "number" }],
    gmfe: [["y_observed:array", "y_predicted:array"]],
    afe: [["y_observed:array", "y_predicted:array"]],
    nrmse: [["nres:array"]],
    guest_limits: [["observed:array"]],
    within_guest: [["observed:array", "predicted:array"]],
    subset_agreement: [["y_observed:array", "y_predicted:array"]],
    gram: [["jacobian:array"]],
    fisher_statistics: [
      ["information:array", "cost:number", "n:integer"],
      { likelihood: "boolean", rankTolerance: "number" }
    ],
    fisher_decomposition: [["information:array"]],
    fisher_statistics_of_decomposition: [
      ["spectrum:array", "inverse:array", "cost:number", "n:integer"],
      { likelihood: "boolean", rankTolerance: "number" }
    ],
    fisher_intervals: [
      ["values:array", "standard_errors:array", "scales:names"],
      { level: "number", dof: "number" }
    ],
    fisher_relative_errors: [["values:array", "standard_errors:array", "scales:names"]],
    posterior_laplace: [["precision:array"], { pids: "pids", opid: "text", rankTolerance: "number" }],
    rank_correlation: [["r:array"]],
    normal_correlation: [["r:array"]],
    log_sd: [["scale:name", "sd:number"]],
    lognormal_cv: [["sigma:number"]],
    mean_se: [["x:array"]],
    sd_se: [["x:array"]],
    quantile: [["x:array", "q:number"]],
    quantiles: [["x:array", "qs:array"]],
    quantile_ci: [["x:array", "q:number"], { level: "number" }],
    prediction_band: [["values:array", "kind:text", "probabilities:array"], { a: "number", b: "number", s: "number" }],
    first_order_given_data: [["x:array", "y:array"], { nBins: "integer" }],
    precise: [["values:array", "rel_tol:number"]],
    interval_parameters: [["low:number", "high:number"], { level: "number", lognormal: "boolean!" }],
    unit_points: [["d:integer", "n:integer"], { design: "name", seed: "seed!", start: "integer" }],
    copula: [["u:array", "r:array"]],
    normal_score_rho: [["m:number", "a:marginal", "b:marginal"], { scale: "text" }],
    nearest_correlation: [["matrix:array"], { maxIterations: "integer", tol: "number" }],
    is_psd: [["matrix:array"], { rtol: "number" }],
    validate_covariance: [["targets:strings", "matrix:array"], { kind: "text", units: "count" }],
    p_values: [["satisfied:booleans", "p0:number", "side:name"], { margin: "number" }],
    confidence_sequence: [["satisfied:booleans"], { level: "number" }],
    decide: [["p_values:array", "alpha:number"]],
    decision: [["p_greater:array", "p_less:array", "p_equivalent:array", "alpha:number"]],
    needed: [["estimate:number", "n:integer", "p0:number", "margin:number", "alpha:number"]],
    family_level: [["level:number", "m:integer"]],
    group_means: [
      ["values:array", "size:integer", "groups:integer"],
      { geometric: "boolean", seed: "seed!" }
    ],
    bands: [["distribution:array", "qs:array"]],
    norm_cdf: [["x:array"]],
    norm_ppf: [["q:array"]],
    t_cdf: [["x:array", "df:array"]],
    t_ppf: [["q:array", "df:array"]],
    chi2_cdf: [["x:array", "df:array"]],
    chi2_ppf: [["q:array", "df:array"]],
    erf: [["x:array"]],
    gamma: [["x:array"]]
  };
  function createStats({ compiler } = {}) {
    if (!compiler) throw new TypeError("createStats needs the compiler of createCompiler");
    const stats = createCalls({
      compiler,
      call: "stats_call",
      feature: "stats",
      ErrorClass: StatsError,
      functions: FUNCTIONS,
      kinds: STATS_KINDS,
      bigints: false
    });
    stats.MIXTURE = Object.freeze(stats.MIXTURE);
    return Object.freeze(stats);
  }

  // sampling.mjs
  var SamplingError = class extends Error {
    /**
     * @param {string} kind the class of the exception of python: `ValueError` or `OverflowError`
     * @param {string} message the message of python
     */
    constructor(kind, message) {
      super(message);
      this.name = "SamplingError";
      this.kind = kind;
    }
  };
  function domainOf(request, value, what = "the domain") {
    if (value === null || typeof value !== "object") {
      throw new TypeError(`${request.name}(): ${what} is an object {lower, upper, values}`);
    }
    return {
      lower: request.number(value.lower, `the lower bound of ${what}`),
      upper: request.number(value.upper, `the upper bound of ${what}`),
      values: value.values ?? null
    };
  }
  function numberOf(value) {
    if (Array.isArray(value)) return value.map(numberOf);
    if (value !== null && typeof value === "object") {
      return Object.hasOwn(value, "value") ? { ...value, value: double(value.value) } : value;
    }
    return double(value);
  }
  function distributionOf(json2) {
    if (json2 === null || typeof json2 !== "object" || Array.isArray(json2)) return json2;
    return Object.fromEntries(
      Object.entries(json2).map(([key, item]) => {
        if (key === "type") return [key, item];
        if (key === "distribution") return [key, distributionOf(item)];
        return [key, numberOf(item)];
      })
    );
  }
  function mapValues(value, fn) {
    if (value === null || typeof value !== "object" || Array.isArray(value)) return value;
    return Object.fromEntries(Object.entries(value).map(([key, item]) => [key, fn(item)]));
  }
  var DOUBLE_OPTIONS = {
    delta: numberOf,
    alpha: numberOf,
    costs: numberOf,
    clamped: (clamped) => mapValues(clamped, numberOf)
  };
  function recordOf(json2) {
    if (json2 === null || typeof json2 !== "object" || Array.isArray(json2)) return json2;
    const record = { ...json2 };
    if (Object.hasOwn(record, "distributions")) record.distributions = mapValues(record.distributions, distributionOf);
    if (Object.hasOwn(record, "references")) record.references = mapValues(record.references, numberOf);
    const options = record.options;
    if (options !== null && typeof options === "object" && !Array.isArray(options)) {
      record.options = Object.fromEntries(
        Object.entries(options).map(([key, item]) => [key, Object.hasOwn(DOUBLE_OPTIONS, key) ? DOUBLE_OPTIONS[key](item) : item])
      );
      const seed = record.options.seed;
      if (typeof seed === "string" && /^[0-9]+$/.test(seed)) record.options.seed = BigInt(seed);
    }
    return record;
  }
  var SEEDLESS = /* @__PURE__ */ new Set(["local", "fit_repeats", "sample_parameters"]);
  function text(name, value, what) {
    if (typeof value !== "string") throw new TypeError(`${name}(): ${what} is a string`);
    return value;
  }
  function hostUnits(name, options) {
    const units = options?.units;
    if (units === void 0 || units === null) return {};
    if (typeof units !== "object" || Array.isArray(units) || units instanceof Map) {
      throw new TypeError(`${name}(): the units are an object of names to expressions`);
    }
    for (const [unit, expression] of Object.entries(units)) {
      if (typeof expression !== "string") {
        throw new TypeError(`${name}(): the expression of the unit '${unit}' is a string`);
      }
    }
    return { units };
  }
  function createSampling({ compiler } = {}) {
    if (!compiler) throw new TypeError("createSampling needs the compiler of createCompiler");
    const call = createCall({
      compiler,
      call: "sampling_call",
      feature: "sampling",
      ErrorClass: SamplingError,
      key: (key) => key
    });
    const run = (name, build) => {
      const request = new Request(name);
      return call(request, { function: name, ...build(request) });
    };
    const reference = (value) => value === void 0 || value === null ? null : toJson(value);
    const sampling = {
      ppf: (distribution, u, ref, options) => run("ppf", (r) => ({
        distribution: toJson(distribution),
        u: r.doubles(u, "u"),
        reference: reference(ref),
        ...hostUnits("ppf", options)
      })),
      cdf: (distribution, x, ref, options) => run("cdf", (r) => ({
        distribution: toJson(distribution),
        x: r.doubles(x, "x"),
        reference: reference(ref),
        ...hostUnits("cdf", options)
      })),
      unit: (distribution, ref, options) => run("unit", () => ({ distribution: toJson(distribution), reference: reference(ref), ...hostUnits("unit", options) })),
      isRelative: (distribution, options) => run("is_relative", () => ({ distribution: toJson(distribution), ...hostUnits("isRelative", options) })),
      normalize: (distribution, options) => distributionOf(run("normalize", () => ({ distribution: toJson(distribution), ...hostUnits("normalize", options) }))),
      distributionText: (distribution, options) => run("distribution_text", () => ({ distribution: toJson(distribution), ...hostUnits("distributionText", options) })),
      parseDistrib: (formula) => run("parse_distrib", () => ({ formula: text("parseDistrib", formula, "formula") })),
      support: (formula) => run("support", () => ({ formula: text("support", formula, "formula") })),
      distributionFromFormula: (formula) => distributionOf(
        run("distribution_from_formula", () => ({
          formula: text("distributionFromFormula", formula, "formula")
        }))
      ),
      domain: (lower, upper, values = "continuous") => run("domain", (r) => ({
        lower: r.number(lower, "lower"),
        upper: r.number(upper, "upper"),
        values: text("domain", values, "values")
      })),
      domains: (sbml) => Object.fromEntries(run("domains", () => ({ sbml: text("domains", sbml, "the SBML") }))),
      clip: (domain, lower, upper, { warn = (message) => console.warn(message) } = {}) => {
        const answer = run("clip", (r) => ({
          domain: domainOf(r, domain),
          lower: r.number(lower, "lower"),
          upper: upper === void 0 || upper === null ? null : r.number(upper, "upper")
        }));
        if (typeof answer === "number") return answer;
        if (answer.warning !== null && typeof warn === "function") warn(answer.warning);
        return answer.interval;
      },
      contains: (domain, value) => run("contains", (r) => ({ domain: domainOf(r, domain), value: r.number(value, "value") })),
      domainText: (domain) => run("domain_text", (r) => ({ domain: domainOf(r, domain) })),
      design: (request) => {
        if (request === null || typeof request !== "object") throw new TypeError("design(): the request is an object");
        const drawn = { ...request };
        if ((drawn.seed === void 0 || drawn.seed === null) && !SEEDLESS.has(drawn.method)) drawn.seed = drawSeed();
        const answer = run("design", () => ({ request: toJson(drawn) }));
        return {
          values: Object.fromEntries(answer.values),
          labels: answer.labels,
          coordinates: Object.fromEntries(answer.coordinates),
          record: recordOf(answer.record),
          warnings: answer.warnings
        };
      },
      unitCube: (record, d) => {
        if (!Number.isInteger(d) || d < 0) throw new TypeError("unitCube(): d is a number of targets");
        return run("unit_cube", () => ({ record: toJson(record), d }));
      },
      localIndex: (record, labels, values, { dim = "local" } = {}) => {
        if (!Array.isArray(labels)) throw new TypeError("localIndex(): the labels are an array of strings");
        return run("local_index", (r) => ({
          record: toJson(record),
          labels: labels.map(String),
          values: r.doubles(values, "values"),
          dim: text("localIndex", dim, "dim")
        }));
      },
      profileDensity: (profile) => run("profile_density", () => ({ profile: toJson(profile) })),
      drawProfile: (x, density, u) => run("draw_profile", (r) => ({ x: r.doubles(x, "x"), density: r.doubles(density, "density"), u: r.doubles(u, "u") }))
    };
    for (const [name, fn] of Object.entries(sampling)) Object.defineProperty(fn, "name", { value: name });
    const constants = run("constants", () => ({}));
    Object.assign(sampling, constants, {
      TYPES: Object.freeze(constants.TYPES),
      ARGUMENTS: Object.freeze(Object.fromEntries(Object.entries(constants.ARGUMENTS).map(([k, v]) => [k, Object.freeze(v)]))),
      VALUE_SET_URL: Object.freeze(constants.VALUE_SET_URL),
      METHODS: Object.freeze(constants.METHODS),
      CUBE_METHODS: Object.freeze(constants.CUBE_METHODS)
    });
    return Object.freeze(sampling);
  }

  // sensitivity.mjs
  var SensitivityError = class extends Error {
    /**
     * @param {string} kind the class of the exception of python, `ValueError`
     * @param {string} message the message of python
     */
    constructor(kind, message) {
      super(message);
      this.name = "SensitivityError";
      this.kind = kind;
    }
  };
  var BOOTSTRAP = { confLevel: "number", numResamples: "integer", seed: "seed", resamples: "array" };
  var FUNCTIONS2 = {
    sobol_sequence: [["d:integer", "n:integer"], { seed: "seed", skip: "integer" }],
    saltelli: [["d:integer", "n:integer"], { seed: "seed", secondOrder: "boolean", skip: "integer" }],
    fast_sample: [["d:integer", "n:integer"], { m: "integer", seed: "seed", phases: "array" }],
    morris_sample: [["d:integer", "trajectories:integer"], { levels: "integer", seed: "seed!" }],
    sobol_indices: [["y:array", "d:integer"], { secondOrder: "boolean", ...BOOTSTRAP }],
    fast_indices: [["y:array", "d:integer"], { m: "integer", ...BOOTSTRAP }],
    morris_effects: [["cube:array", "y:array"], { levels: "integer", ...BOOTSTRAP }],
    classify: [["values:array"], { kind: "text" }],
    classification_symbols: [["values:array"], { kind: "text" }]
  };
  function createSensitivity({ compiler } = {}) {
    if (!compiler) throw new TypeError("createSensitivity needs the compiler of createCompiler");
    const sensitivity = createCalls({
      compiler,
      call: "sensitivity_call",
      feature: "sensitivity",
      ErrorClass: SensitivityError,
      functions: FUNCTIONS2
    });
    const classes = Object.fromEntries(
      Object.entries(sensitivity.CLASSES).map(([name, list]) => [name, Object.freeze(list.map(Object.freeze))])
    );
    sensitivity.CLASSES = Object.freeze(classes);
    return Object.freeze(sensitivity);
  }

  // chaos.mjs
  var ChaosError = class extends Error {
    /**
     * @param {string} kind the class of the exception of python, `ValueError`
     * @param {string} message the message of python
     */
    constructor(kind, message) {
      super(message);
      this.name = "ChaosError";
      this.kind = kind;
    }
  };
  var FUNCTIONS3 = {
    expansion: [["d:integer", "degree:integer"], { q: "number", maxInteraction: "integer" }],
    supported: [["n:integer", "terms:integer"]],
    design_matrix: [["u:array", "multi_indices:array"]],
    predict: [["u:array", "multi_indices:array", "coefficients:array"]],
    fit: [
      ["u:array", "y:array"],
      { degree: "integer", q: "number", maxInteraction: "integer", parameters: "strings" }
    ]
  };
  function createChaos({ compiler } = {}) {
    if (!compiler) throw new TypeError("createChaos needs the compiler of createCompiler");
    return Object.freeze(
      createCalls({ compiler, call: "chaos_call", feature: "chaos", ErrorClass: ChaosError, functions: FUNCTIONS3 })
    );
  }

  // uncertainty.mjs
  var UncertaintyError = class extends Error {
    /**
     * @param {string} kind the class of the exception of python, `ValueError` mostly
     * @param {string} message the message of python
     */
    constructor(kind, message) {
      super(message);
      this.name = "UncertaintyError";
      this.kind = kind;
    }
  };
  function createUncertainty({ compiler } = {}) {
    if (!compiler) throw new TypeError("createUncertainty needs the compiler of createCompiler");
    const run = createCall({
      compiler,
      call: "sampling_call",
      feature: "sampling",
      ErrorClass: UncertaintyError,
      key: (key) => key,
      // a seed past the integers a double holds is the string of its digits
      item: (key, value) => key === "seed" && typeof value === "string" && /^[0-9]+$/.test(value) ? BigInt(value) : value
    });
    const call = (json2, request = new Request(json2.function)) => run(request, json2);
    const closing = new FinalizationRegistry((handle) => {
      try {
        call({ function: "propagation_close", handle });
      } catch {
      }
    });
    class Propagation {
      #handle;
      constructor(request) {
        if (request === null || typeof request !== "object" || Array.isArray(request)) {
          throw new TypeError("Propagation(): the request is an object");
        }
        const drawn = { ...request };
        if (drawn.seed === void 0 || drawn.seed === null) drawn.seed = drawSeed();
        this.#handle = call({ function: "propagation_open", request: toJson(drawn) }).handle;
        closing.register(this, this.#handle, this);
      }
      /** A call of the open propagation. */
      #call(name, fields = {}, doubles2 = new Request(`propagation_${name}`)) {
        if (this.#handle === null) throw new Error("The propagation is closed.");
        return call({ function: `propagation_${name}`, handle: this.#handle, ...fields }, doubles2);
      }
      /** The next ask: the draws of a block of a scenario, the pending blocks or done. */
      ask() {
        const answer = this.#call("ask");
        return answer.kind === "draws" ? { ...answer, values: Object.fromEntries(answer.values) } : answer;
      }
      /** Tells the outputs of the draws `start..stop` in every scenario; only they cross. */
      tell(start, stop, outputs) {
        if (!Number.isInteger(start) || !Number.isInteger(stop) || start < 0 || stop < 0) {
          throw new TypeError("tell(): start and stop are draws, integers which are not negative");
        }
        if (outputs === null || typeof outputs !== "object") {
          throw new TypeError("tell(): the outputs are an object of the scenarios");
        }
        const doubles2 = new Request("tell");
        const encoded = Object.fromEntries(
          Object.entries(outputs).map(([scenario, byOutput]) => {
            if (byOutput === null || typeof byOutput !== "object") {
              throw new TypeError(`tell(): the outputs of the scenario '${scenario}' are an object of the outputs`);
            }
            return [
              scenario,
              Object.fromEntries(
                Object.entries(byOutput).map(([output, values]) => [
                  output,
                  doubles2.vector(values, `tell(): the values of the output '${output}' of the scenario '${scenario}'`)
                ])
              )
            ];
          })
        );
        this.#call("tell", { start, stop, outputs: encoded }, doubles2);
      }
      /** The summaries of the outputs with their Monte Carlo errors, a row each. */
      summary({ outputs, quantiles, level } = {}) {
        const doubles2 = new Request("summary");
        const fields = {};
        if (outputs !== void 0 && outputs !== null) fields.names = Array.from(outputs, String);
        if (quantiles !== void 0 && quantiles !== null) fields.quantiles = doubles2.vector(quantiles, "summary(): the quantiles");
        if (level !== void 0 && level !== null) fields.level = doubles2.vector([level], "summary(): the level");
        return this.#call("summary", fields, doubles2);
      }
      /** The report of the hypotheses, a row each. */
      report() {
        return this.#call("report");
      }
      /** The record of the propagation. */
      record() {
        return this.#call("state").record;
      }
      /** The rounds of the adaptive number of draws. */
      rounds() {
        return this.#call("state").rounds;
      }
      /** The warnings, which python logs. */
      get warnings() {
        return this.#call("state").warnings;
      }
      /** The number of draws. */
      get n() {
        return this.#call("state").n;
      }
      /** The outputs told, in the order of the first tell. */
      get outputs() {
        return this.#call("state").outputs;
      }
      /** Drops the propagation from the module; a later call throws. */
      close() {
        if (this.#handle === null) return;
        closing.unregister(this);
        call({ function: "propagation_close", handle: this.#handle });
        this.#handle = null;
      }
    }
    const uncertainMoments = (distribution, unit = null, options = {}) => {
      const { warn = (message) => console.warn(message) } = options;
      if (distribution === null || typeof distribution !== "object") {
        throw new TypeError("uncertainMoments(): the distribution is an object of its to_dict");
      }
      if (unit !== null && typeof unit !== "string") throw new TypeError("uncertainMoments(): the unit is a string");
      const { moments, warnings } = call({
        function: "uncertain_moments",
        distribution: toJson(distribution),
        unit,
        ...hostUnits("uncertainMoments", options)
      });
      if (typeof warn === "function") for (const warning of warnings) warn(warning);
      return moments;
    };
    Object.defineProperty(uncertainMoments, "name", { value: "uncertainMoments" });
    const constants = call({ function: "uncertainty_constants" });
    return Object.freeze({
      Propagation,
      uncertainMoments,
      ...constants,
      DESIGNS: Object.freeze(constants.DESIGNS),
      QUANTILES: Object.freeze(Array.from(constants.QUANTILES))
    });
  }

  // summary.mjs
  var WHISKERS = 1.5;
  var DEFAULT_BINS = 20;
  function finite(values) {
    const kept = [];
    for (const value of values) if (Number.isFinite(value)) kept.push(value + 0);
    return kept;
  }
  function percentile2(sorted, q) {
    if (!(q >= 0 && q <= 100)) {
      throw new RangeError(`percentiles must be in the range [0, 100], not ${String(q)}`);
    }
    const n = sorted.length;
    if (n === 0) throw new RangeError("the percentile of an empty sample");
    const at = q / 100 * (n - 1);
    let low;
    let high;
    let t;
    if (at >= n - 1) {
      low = n - 1;
      high = n - 1;
      t = at - -1;
    } else {
      low = Math.floor(at);
      high = low + 1;
      t = at - low;
    }
    const a = sorted[low];
    const b = sorted[high];
    const difference = b - a;
    return t >= 0.5 ? b - difference * (1 - t) : a + difference * t;
  }
  function boxStats(values, whis = WHISKERS) {
    const x = finite(values);
    if (x.length === 0) return null;
    const sorted = Float64Array.from(x).sort();
    const q1 = percentile2(sorted, 25);
    const median = percentile2(sorted, 50);
    const q3 = percentile2(sorted, 75);
    const iqr = q3 - q1;
    const low = q1 - whis * iqr;
    const high = q3 + whis * iqr;
    let insideHigh = null;
    let insideLow = null;
    for (const v of x) {
      if (v <= high && (insideHigh === null || v > insideHigh)) insideHigh = v;
      if (v >= low && (insideLow === null || v < insideLow)) insideLow = v;
    }
    const highWhisker = insideHigh !== null && insideHigh > q3 ? insideHigh : q3;
    const lowWhisker = insideLow !== null && insideLow < q1 ? insideLow : q1;
    return {
      low_whisker: lowWhisker,
      q1,
      median,
      q3,
      high_whisker: highWhisker,
      outliers: x.filter((v) => v < lowWhisker || v > highWhisker)
    };
  }
  function histogram(values, bins = DEFAULT_BINS) {
    if (!Number.isInteger(bins) || bins < 1) {
      throw new TypeError(`the number of bins is a positive integer, not ${String(bins)}`);
    }
    const x = finite(values);
    if (x.length === 0) return null;
    let first = x[0];
    let last = x[0];
    for (const v of x) {
      if (v < first) first = v;
      if (v > last) last = v;
    }
    const [lo, hi] = [first, last];
    if (first === last) {
      first -= 0.5;
      last += 0.5;
    }
    const edges = linspace(first, last, bins);
    if (!increasing(edges)) return widened(x, lo, hi, bins);
    const delta = last - first;
    const counts = new Array(bins).fill(0);
    for (const v of x) {
      let index = Math.trunc((v - first) / delta * bins);
      if (index === bins) index -= 1;
      if (v < edges[index]) index -= 1;
      if (v >= edges[index + 1] && index !== bins - 1) index += 1;
      counts[index] += 1;
    }
    return { edges, counts };
  }
  function linspace(first, last, bins) {
    const delta = last - first;
    const step = delta / bins;
    const edges = new Array(bins + 1);
    for (let i = 0; i < bins; i++) edges[i] = step === 0 ? i / bins * delta + first : i * step + first;
    edges[bins] = last;
    return edges;
  }
  function increasing(edges) {
    for (let i = 0; i < edges.length; i++) {
      if (!Number.isFinite(edges[i])) return false;
      if (i > 0 && !(edges[i - 1] < edges[i])) return false;
    }
    return true;
  }
  function widened(x, lo, hi, bins) {
    const low = lo - 0.5;
    const high = hi + 0.5;
    let edges;
    if (Number.isFinite(high - low)) {
      edges = linspace(low, high, bins);
    } else {
      edges = new Array(bins + 1);
      for (let i = 0; i < bins; i++) edges[i] = low * ((bins - i) / bins) + high * (i / bins);
      edges[bins] = high;
    }
    const counts = new Array(bins).fill(0);
    for (const v of x) {
      let left = 1;
      let right = bins;
      while (left < right) {
        const middle = left + right >>> 1;
        if (edges[middle] <= v) left = middle + 1;
        else right = middle;
      }
      counts[left - 1] += 1;
    }
    return { edges, counts };
  }

  // inline.mjs
  var WORKER_SOURCE = '(() => {\n  // calls.mjs\n  var LITTLE_ENDIAN = new Uint8Array(new Float64Array([1]).buffer)[7] === 63;\n  var I64 = [-(2n ** 63n), 2n ** 63n - 1n];\n  var U64_MAX = 2n ** 64n - 1n;\n  var KINDS = Object.freeze({\n    /** numbers of any shape */\n    array: (request, value, what) => request.doubles(value, what),\n    number: (request, value, what) => request.number(value, what),\n    integer: (request, value, what) => request.integer(value, what),\n    seed: (request, value, what) => request.integer(value, what, U64_MAX),\n    boolean: (request, value, what) => {\n      if (typeof value !== "boolean") throw new TypeError(`${request.name}(): ${what} is a boolean`);\n      return value;\n    },\n    text: (request, value, what) => {\n      if (typeof value !== "string") throw new TypeError(`${request.name}(): ${what} is a string`);\n      return value;\n    },\n    /** texts, each as `String` writes it (`str` of python) */\n    strings: (request, value, what) => {\n      if (value === null || typeof value === "string" || typeof value[Symbol.iterator] !== "function") {\n        throw new TypeError(`${request.name}(): ${what} is an array of strings`);\n      }\n      return Array.from(value, String);\n    }\n  });\n  var NON_FINITE = Object.freeze({ inf: Infinity, "-inf": -Infinity, nan: NaN });\n  function seedDigits(seed, what) {\n    if (seed === void 0 || seed === null) return void 0;\n    const valid = typeof seed === "bigint" ? seed >= 0n && seed <= U64_MAX : Number.isSafeInteger(seed) && seed >= 0;\n    if (!valid) {\n      throw new RangeError(`${what} is an integer of [0, 2^64), a bigint past 2^53, not ${String(seed)}`);\n    }\n    return seed.toString();\n  }\n  var U64_MASK = (1n << 64n) - 1n;\n  function withSeed(text, digits) {\n    if (digits === void 0) return text;\n    return text === "{}" ? `{"seed":${digits}}` : `${text.slice(0, -1)},"seed":${digits}}`;\n  }\n  var BIG_SEED = /("seed"\\s*:\\s*)([0-9]{16,})(?=\\s*[,}\\]])/g;\n  function u64Mark() {\n    const bits = Array.from(\n      globalThis.crypto.getRandomValues(new Uint32Array(2)),\n      (word) => word.toString(16).padStart(8, "0")\n    ).join("");\n    return { text: `u64:${bits}:`, json: `\\\\u0001u64:${bits}:` };\n  }\n  function integerOf(digits) {\n    const value = Number(digits);\n    return Number.isSafeInteger(value) ? value : BigInt(digits);\n  }\n  function parseJson(text) {\n    BIG_SEED.lastIndex = 0;\n    if (!BIG_SEED.test(text)) return JSON.parse(text);\n    const mark = u64Mark();\n    return JSON.parse(\n      text.replace(BIG_SEED, (_, field, digits) => `${field}"${mark.json}${digits}"`),\n      (_key, value) => typeof value === "string" && value.startsWith(mark.text) ? integerOf(value.slice(mark.text.length)) : value\n    );\n  }\n  function stringifyJson(value, replacer) {\n    let mark;\n    const text = JSON.stringify(value, function replace(key, item) {\n      const replaced = replacer === void 0 ? item : replacer.call(this, key, item);\n      if (typeof replaced !== "bigint") return replaced;\n      mark ??= u64Mark();\n      return `${mark.text}${replaced}`;\n    });\n    if (mark === void 0) return text;\n    return text.replaceAll(new RegExp(`"\\\\${mark.json}(-?[0-9]+)"`, "g"), "$1");\n  }\n\n  // stepper.mjs\n  var STEPPER_EXPORTS = [\n    "engine_stepper_new",\n    "engine_stepper_advance",\n    "engine_stepper_set_state",\n    "engine_stepper_state",\n    "engine_stepper_parameters",\n    "engine_stepper_set_parameters",\n    "engine_stepper_set_values",\n    "engine_stepper_readout",\n    "engine_stepper_values",\n    "engine_stepper_copy",\n    "engine_stepper_release"\n  ];\n  var TOKEN = /* @__PURE__ */ Symbol("stepper");\n  function pairsOf(values, what) {\n    let pairs;\n    if (values instanceof Map) pairs = [...values];\n    else if (values !== null && typeof values === "object" && typeof values[Symbol.iterator] === "function") {\n      pairs = [...values];\n    } else if (values !== null && typeof values === "object") pairs = Object.entries(values);\n    else throw new TypeError(`${what} are neither an object nor pairs of id and value`);\n    for (const pair of pairs) {\n      if (!Array.isArray(pair) || pair.length !== 2 || typeof pair[0] !== "string") {\n        throw new TypeError(`${what} are no pairs of an id and a value`);\n      }\n    }\n    return pairs;\n  }\n  function doublesOf(values, what) {\n    if (values instanceof Float64Array) return values;\n    if (Array.isArray(values) || ArrayBuffer.isView(values)) return Float64Array.from(values, Number);\n    throw new TypeError(`${what} is no array of numbers`);\n  }\n  function stateIdsOf(description) {\n    return description.states.map(\n      (state) => state.kind?.species?.stores_concentration ? `[${state.id}]` : state.id\n    );\n  }\n  function createStepper(instance, { settings = {}, changes = {}, seed } = {}) {\n    if (!STEPPER_EXPORTS.every((name) => typeof instance.exports[name] === "function")) {\n      throw new UnsupportedError("this engine has no steppers");\n    }\n    if (settings === null || typeof settings !== "object" || Array.isArray(settings)) {\n      throw new TypeError("the settings of a stepper are no object");\n    }\n    const pairs = pairsOf(changes, "the changes of a stepper");\n    for (const [id, value] of pairs) {\n      if (typeof value !== "number" || !Number.isFinite(value)) {\n        throw new TypeError(`the change of ${id} is ${value}, no finite number`);\n      }\n    }\n    const input = withSeed(JSON.stringify({ settings, changes: pairs }), seedDigits(seed, "the seed of a stepper"));\n    const code = instance.call(instance.exports.engine_stepper_new, input);\n    const { header, values } = instance.valuesOutput(code, "engine_stepper_new");\n    const shared = {\n      instance,\n      stateIds: stateIdsOf(instance.description),\n      parameterIds: instance.description.parameters.map((p) => p.id),\n      parameterIndex: /* @__PURE__ */ new Map()\n    };\n    instance.description.parameters.forEach((p, at) => {\n      if (!shared.parameterIndex.has(p.id)) shared.parameterIndex.set(p.id, at);\n    });\n    return new Stepper(TOKEN, shared, header, values);\n  }\n  var Stepper = class _Stepper {\n    constructor(token, shared, { stepper, time }, state) {\n      if (token !== TOKEN) throw new TypeError("use instance.stepper()");\n      this._shared = shared;\n      this._id = stepper;\n      this._time = time;\n      this._state = state;\n      this._readout = null;\n      this._closed = false;\n    }\n    /** The selection of every value of the state: `[S]` of a species which stores its concentration. */\n    get stateIds() {\n      return [...this._shared.stateIds];\n    }\n    /** The ids of the parameters of the model, in their order. */\n    get parameterIds() {\n      return [...this._shared.parameterIds];\n    }\n    /** The state, a new `Float64Array` in the order of `stateIds`. */\n    get state() {\n      this._check();\n      return Float64Array.from(this._state);\n    }\n    /** The time of the state. */\n    get time() {\n      this._check();\n      return this._time;\n    }\n    /** The parameters, a new `Float64Array` in the order of `parameterIds`. */\n    get parameters() {\n      const instance = this._instance();\n      const code = instance.guard(() => instance.exports.engine_stepper_parameters(this._id));\n      return instance.valuesOutput(code, "engine_stepper_parameters").values;\n    }\n    /**\n     * Integrates from `state` at `t0` (the state and the time of the stepper without them) to `t1`\n     * and gives `{ state, time, steps, rejected }`; the stepper holds that state afterwards.\n     */\n    advance(t1, { state, t0 } = {}) {\n      const instance = this._instance();\n      const y = state === void 0 || state === null ? this._state : doublesOf(state, "the state");\n      const start = t0 === void 0 || t0 === null ? this._time : Number(t0);\n      const ptr = instance.writeDoubles(y);\n      const code = instance.guard(\n        () => instance.exports.engine_stepper_advance(this._id, ptr, y.length, start, Number(t1))\n      );\n      const { header, values } = instance.valuesOutput(code, "engine_stepper_advance");\n      this._state = values;\n      this._time = header.time;\n      return { state: Float64Array.from(values), time: header.time, steps: header.steps, rejected: header.rejected };\n    }\n    /** Sets the state and its time (the time of the stepper without one), without integrating. */\n    setState(state, time) {\n      const instance = this._instance();\n      const y = Float64Array.from(doublesOf(state, "the state"));\n      const t = time === void 0 || time === null ? this._time : Number(time);\n      const ptr = instance.writeDoubles(y);\n      const code = instance.guard(() => instance.exports.engine_stepper_set_state(this._id, ptr, y.length, t));\n      instance.valuesOutput(code, "engine_stepper_set_state");\n      this._state = y;\n      this._time = t;\n    }\n    /** Sets parameters by their id (an object, a `Map` or pairs) for the advances after it. */\n    setParameters(values) {\n      const instance = this._instance();\n      const pairs = pairsOf(values, "the parameters");\n      const flat = new Float64Array(2 * pairs.length);\n      pairs.forEach(([id, value], i) => {\n        const at = this._shared.parameterIndex.get(id);\n        if (at === void 0) {\n          throw new EngineError("request", `model ${instance.description.id} has no parameter ${id}`);\n        }\n        flat[2 * i] = at;\n        flat[2 * i + 1] = typeof value === "number" ? value : NaN;\n      });\n      const ptr = instance.writeDoubles(flat);\n      const code = instance.guard(\n        () => instance.exports.engine_stepper_set_parameters(this._id, ptr, pairs.length)\n      );\n      instance.valuesOutput(code, "engine_stepper_set_parameters");\n    }\n    /**\n     * Sets values by selection (an object, a `Map` or pairs), one after the other in their order:\n     * `S` the amount of a species, `[S]` its concentration (converted with the size of its\n     * compartment at that point), any other id the value of its entity; a compartment keeps the\n     * amounts of the species which store their amount (a species which stores its concentration\n     * keeps it). Each value a finite number.\n     */\n    setValues(values) {\n      const instance = this._instance();\n      const pairs = pairsOf(values, "the values");\n      for (const [id, value] of pairs) {\n        if (typeof value !== "number" || !Number.isFinite(value)) {\n          throw new TypeError(`the value of ${id} is ${value}, no finite number`);\n        }\n      }\n      const code = instance.guard(() => {\n        const bytes = instance.encoder.encode(JSON.stringify(pairs));\n        const ptr = instance.inputBuffer(bytes.length);\n        new Uint8Array(instance.memory.buffer, ptr, bytes.length).set(bytes);\n        return instance.exports.engine_stepper_set_values(this._id, ptr, bytes.length);\n      });\n      const { header, values: state } = instance.valuesOutput(code, "engine_stepper_set_values");\n      this._state = state;\n      this._time = header.time;\n    }\n    /**\n     * The values of the selections at the time and the state of the stepper, a `Float64Array` in\n     * their order: the selections of a simulation, the rates of change `X\'` and the elasticities\n     * `uec(R, S)` (see `Readout` of the engine); the selections are resolved once and kept for the\n     * reads of the same ones.\n     */\n    values(selections) {\n      const instance = this._instance();\n      if (!Array.isArray(selections) || !selections.every((id) => typeof id === "string")) {\n        throw new TypeError("the selections are no array of ids");\n      }\n      const key = JSON.stringify(selections);\n      if (this._readout !== key) {\n        const code2 = instance.guard(() => {\n          const bytes = instance.encoder.encode(key);\n          const ptr = instance.inputBuffer(bytes.length);\n          new Uint8Array(instance.memory.buffer, ptr, bytes.length).set(bytes);\n          return instance.exports.engine_stepper_readout(this._id, ptr, bytes.length);\n        });\n        this._readout = null;\n        instance.valuesOutput(code2, "engine_stepper_readout");\n        this._readout = key;\n      }\n      const code = instance.guard(() => instance.exports.engine_stepper_values(this._id));\n      return instance.valuesOutput(code, "engine_stepper_values").values;\n    }\n    /** A copy by its state in the same instance, which advances with the bits of this one. */\n    copy() {\n      const instance = this._instance();\n      const code = instance.guard(() => instance.exports.engine_stepper_copy(this._id));\n      const { header, values } = instance.valuesOutput(code, "engine_stepper_copy");\n      return new _Stepper(TOKEN, this._shared, header, values);\n    }\n    /** Releases the stepper in its instance; a repeated close is harmless. */\n    close() {\n      if (this._closed) return;\n      this._closed = true;\n      const { instance } = this._shared;\n      if (!instance.trapped) instance.guard(() => instance.exports.engine_stepper_release(this._id));\n    }\n    /** Throws for a closed stepper. */\n    _check() {\n      if (this._closed) throw new EngineError("request", "the stepper is closed");\n    }\n    /** The instance of an open stepper which did not trap. */\n    _instance() {\n      this._check();\n      const { instance } = this._shared;\n      if (instance.trapped) {\n        throw new EngineError("internal", "the instance trapped before and is not used again");\n      }\n      return instance;\n    }\n  };\n\n  // loader.mjs\n  var MODEL_CONTRACT = "model/2";\n  var MAX_MEMORY_PAGES = 65536;\n  var ENGINE_SECTION = "sbmlsim.engine";\n  var ENGINE_OUTPUT_FORMAT = 3;\n  var WASI = "wasi_snapshot_preview1";\n  var ENGINE_EXPORTS = [\n    "engine_alloc",\n    "engine_free",\n    "engine_load",\n    "engine_simulate",\n    "engine_output_ptr",\n    "engine_output_len",\n    "engine_stats_ptr"\n  ];\n  var STATS_NAMES = [\n    "steps",\n    "rhs_evals",\n    "jacobian_evals",\n    "jacobian_rhs_evals",\n    "jacobian_fallbacks",\n    "linear_setups",\n    "error_test_failures",\n    "nonlinear_iterations",\n    "nonlinear_convergence_failures",\n    "root_evals",\n    "integrations",\n    "probe_rhs_evals",\n    "steady_state_rhs_evals",\n    "linear_iterations",\n    "linear_convergence_failures",\n    "jacobian_vector_evals",\n    "preconditioner_evals",\n    "preconditioner_solves",\n    "sensitivity_rhs_evals",\n    "sensitivity_model_rhs_evals",\n    "sensitivity_jac_p_evals",\n    "stability_order_reductions",\n    "last_order",\n    "current_order",\n    "actual_initial_time_step",\n    "last_time_step",\n    "current_time_step",\n    "current_time"\n  ];\n  var STATS_COUNTS = 24;\n  var LITTLE_ENDIAN2 = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;\n  var EngineError = class extends Error {\n    constructor(kind, message, { flag, time } = {}) {\n      super(`${kind}: ${message}`);\n      this.name = "EngineError";\n      this.kind = kind;\n      this.detail = message;\n      if (flag !== void 0) this.flag = flag;\n      if (time !== void 0) this.time = time === null ? NaN : time;\n    }\n  };\n  var UnsupportedError = class extends EngineError {\n    constructor(message) {\n      super("unsupported", message);\n      this.name = "UnsupportedError";\n    }\n  };\n  var WasiExit = class extends Error {\n    constructor(code) {\n      super(`engine.wasm called proc_exit(${code})`);\n      this.name = "WasiExit";\n      this.code = code;\n    }\n  };\n  async function toModule(source, what) {\n    if (source instanceof WebAssembly.Module) return source;\n    try {\n      return await WebAssembly.compile(source);\n    } catch (error) {\n      throw new Error(`${what} does not compile: ${error.message}`);\n    }\n  }\n  function memoryMinimum(engineModule) {\n    const sections = WebAssembly.Module.customSections(engineModule, ENGINE_SECTION);\n    if (sections.length !== 1) {\n      throw new Error(\n        `engine.wasm has no custom section ${ENGINE_SECTION} with the minimum of its memory and the version of its output (the build script of sbmlsim-host adds it)`\n      );\n    }\n    const { memory_minimum_pages: pages, output_format: format } = JSON.parse(\n      new TextDecoder().decode(sections[0])\n    );\n    if (format === void 0) {\n      throw new Error(\n        `engine.wasm declares no output format in its section ${ENGINE_SECTION}, this loader reads ${ENGINE_OUTPUT_FORMAT}`\n      );\n    }\n    if (format !== ENGINE_OUTPUT_FORMAT) {\n      throw new Error(\n        `engine.wasm writes the output format ${format}, this loader reads ${ENGINE_OUTPUT_FORMAT}`\n      );\n    }\n    if (!Number.isInteger(pages) || pages < 0 || pages > MAX_MEMORY_PAGES) {\n      throw new Error(`engine.wasm declares a memory of ${pages} pages`);\n    }\n    return pages;\n  }\n  function wasiImports(engineModule, getMemory, out) {\n    let calls = 0;\n    const decoders = /* @__PURE__ */ new Map();\n    const lines = /* @__PURE__ */ new Map();\n    const view = () => new DataView(getMemory().buffer);\n    const write = (fd, bytes) => {\n      if (!decoders.has(fd)) decoders.set(fd, new TextDecoder());\n      let text = (lines.get(fd) ?? "") + decoders.get(fd).decode(bytes, { stream: true });\n      let newline;\n      while ((newline = text.indexOf("\\n")) >= 0) {\n        (fd === 2 ? out.error : out.log)(text.slice(0, newline));\n        text = text.slice(newline + 1);\n      }\n      lines.set(fd, text);\n    };\n    const provided = {\n      fd_write(fd, iovs, iovsLen, nwritten) {\n        calls += 1;\n        if (fd !== 1 && fd !== 2) return 8;\n        const memory = view();\n        let total = 0;\n        for (let i = 0; i < iovsLen >>> 0; i += 1) {\n          const ptr = memory.getUint32((iovs >>> 0) + 8 * i, true);\n          const len = memory.getUint32((iovs >>> 0) + 8 * i + 4, true);\n          write(fd, new Uint8Array(getMemory().buffer, ptr, len));\n          total += len;\n        }\n        memory.setUint32(nwritten >>> 0, total, true);\n        return 0;\n      },\n      proc_exit(code) {\n        calls += 1;\n        throw new WasiExit(code);\n      },\n      environ_get() {\n        calls += 1;\n        return 0;\n      },\n      environ_sizes_get(count, size) {\n        calls += 1;\n        const memory = view();\n        memory.setUint32(count >>> 0, 0, true);\n        memory.setUint32(size >>> 0, 0, true);\n        return 0;\n      },\n      clock_time_get() {\n        calls += 1;\n        throw new Error("engine.wasm called WASI clock_time_get: the engine reads no clock");\n      },\n      random_get() {\n        calls += 1;\n        throw new Error("engine.wasm called WASI random_get: the engine draws no random bytes");\n      }\n    };\n    const imports = {};\n    for (const { module, name, kind } of WebAssembly.Module.imports(engineModule)) {\n      if (module !== WASI || kind !== "function") continue;\n      imports[name] = provided[name] ?? (() => {\n        calls += 1;\n        throw new Error(`engine.wasm called WASI ${name}, which the loader does not provide`);\n      });\n    }\n    return { imports, calls: () => calls };\n  }\n  function checkRuntime(engineModule, mathlibModule) {\n    let memory = false;\n    for (const { module, name, kind } of WebAssembly.Module.imports(engineModule)) {\n      if (module === "env" && name === "memory" && kind === "memory") memory = true;\n      else if ((module === "model" || module === WASI) && kind === "function") continue;\n      else throw new Error(`engine.wasm imports ${module}.${name}`);\n    }\n    if (!memory) throw new Error("engine.wasm imports no memory");\n    const exports = new Set(WebAssembly.Module.exports(engineModule).map((e) => e.name));\n    for (const name of ENGINE_EXPORTS) {\n      if (!exports.has(name)) throw new Error(`engine.wasm does not export ${name}`);\n    }\n    const [mathImport] = WebAssembly.Module.imports(mathlibModule);\n    if (mathImport) {\n      throw new Error(\n        `mathlib.wasm imports ${mathImport.module}.${mathImport.name}, it imports nothing`\n      );\n    }\n  }\n  function validateModelBytes(source) {\n    const bytes = source instanceof ArrayBuffer ? new Uint8Array(source) : ArrayBuffer.isView(source) ? new Uint8Array(source.buffer, source.byteOffset, source.byteLength) : null;\n    if (!bytes || bytes.length < 8) throw new Error("model.wasm is not a WASM binary");\n    let pos = 8;\n    const leb = (end) => {\n      let value = 0;\n      for (let shift = 0; shift < 35 && pos < end; shift += 7) {\n        const byte = bytes[pos++];\n        value += (byte & 127) * 2 ** shift;\n        if (!(byte & 128)) return value;\n      }\n      throw new Error("invalid model.wasm section encoding");\n    };\n    while (pos < bytes.length) {\n      const id = bytes[pos++];\n      const length = leb(bytes.length);\n      const end = pos + length;\n      if (end > bytes.length) throw new Error("invalid model.wasm section length");\n      if (id === 1) {\n        const count = leb(end);\n        for (let i = 0; i < count; i++) {\n          if (bytes[pos++] !== 96) throw new Error("model.wasm has an unsupported type");\n          for (let vector = 0; vector < 2; vector++) {\n            const n = leb(end);\n            for (let j = 0; j < n; j++) {\n              if (pos >= end || ![127, 126, 125, 124, 123].includes(bytes[pos++])) {\n                throw new Error("model.wasm has an unsupported reference type");\n              }\n            }\n          }\n        }\n      }\n      if (id === 13) throw new Error("model.wasm must not define exception tags");\n      if ([4, 5, 8, 9, 11, 12].includes(id)) {\n        if (id === 8 || id === 12 || leb(end) !== 0) {\n          throw new Error("model.wasm must not define tables, memories, a start function, elements or data");\n        }\n      }\n      if (id === 6) {\n        const count = leb(end);\n        for (let i = 0; i < count; i++) {\n          const type = bytes[pos++];\n          if (![127, 126, 125, 124].includes(type)) throw new Error("model.wasm has an unsupported global type");\n          if (bytes[pos++] !== 0) throw new Error("model.wasm must not define mutable globals");\n          const op = bytes[pos++];\n          if (op === 65 || op === 66) {\n            let n = 0;\n            while (pos < end && n++ < 10 && bytes[pos++] & 128) {\n            }\n          } else if (op === 67) pos += 4;\n          else if (op === 68) pos += 8;\n          else throw new Error("model.wasm has an unsupported global initializer");\n          if (pos >= end || bytes[pos++] !== 11) throw new Error("model.wasm has an invalid global initializer");\n        }\n      }\n      pos = end;\n    }\n  }\n  function withModelStubs(exports, desc) {\n    if (typeof exports.model_jac_p !== "function") {\n      if (desc.jacobian_p != null) throw new Error("model.wasm lacks the model_jac_p of its description");\n      exports = { ...exports, model_jac_p() {\n        throw new Error("model.wasm has no parameter Jacobian");\n      } };\n    }\n    if (typeof exports.model_propensity !== "function") {\n      if (desc.stochastic?.propensity) throw new Error("model.wasm lacks the model_propensity of its description");\n      exports = { ...exports, model_propensity() {\n        throw new Error("model.wasm has no kinetic law of a reaction");\n      } };\n    }\n    const names = ["model_lu_fingerprint", "model_lu_refactor", "model_lu_solve"];\n    const present = names.filter((name) => typeof exports[name] === "function").length;\n    if (present === names.length) return exports;\n    if (present !== 0) {\n      throw new Error("model.wasm exports some of the functions of the kernel of the sparse LU, not all");\n    }\n    const missing = () => {\n      throw new Error("model.wasm has no kernel of the sparse LU");\n    };\n    return { ...exports, model_lu_fingerprint: () => 0n, model_lu_refactor: missing, model_lu_solve: missing };\n  }\n  function checkModel(modelModule, mathlibModule) {\n    const math = new Set(\n      WebAssembly.Module.exports(mathlibModule).filter((e) => e.kind === "function").map((e) => e.name)\n    );\n    let memory = false;\n    for (const { module, name, kind } of WebAssembly.Module.imports(modelModule)) {\n      if (module === "env" && name === "memory" && kind === "memory") memory = true;\n      else if (module === "math" && kind === "function" && math.has(name)) continue;\n      else {\n        throw new Error(\n          `model.wasm imports ${module}.${name}, which is neither env.memory nor a function of mathlib`\n        );\n      }\n    }\n    if (!memory) throw new Error("model.wasm does not import env.memory");\n  }\n  function jsonText(value) {\n    return typeof value === "string" ? value : stringifyJson(value);\n  }\n  async function createRuntime({\n    engine,\n    mathlib,\n    console: out = globalThis.console,\n    maxMemoryPages = MAX_MEMORY_PAGES\n  }) {\n    const engineModule = await toModule(engine, "engine.wasm");\n    const mathlibModule = await toModule(mathlib, "mathlib.wasm");\n    checkRuntime(engineModule, mathlibModule);\n    const minimum = memoryMinimum(engineModule);\n    if (!Number.isSafeInteger(maxMemoryPages) || maxMemoryPages < minimum || maxMemoryPages > MAX_MEMORY_PAGES) {\n      throw new Error(`maxMemoryPages must be between ${minimum} and ${MAX_MEMORY_PAGES}`);\n    }\n    return {\n      /** The compiled modules, which a worker gets to create a runtime of its own. */\n      modules: { engine: engineModule, mathlib: mathlibModule },\n      /**\n       * Instantiates a model (a `WebAssembly.Module` or the bytes of `model.wasm`) with its\n       * description (the text of `model.json` or its object) and loads it into a new engine.\n       * Asynchronous (a Promise of the instance): bytes compile with `WebAssembly.compile`, which\n       * browsers require for modules above a few KB on the main thread.\n       */\n      async instantiate(modelWasm, description) {\n        const descText = jsonText(description);\n        const desc = typeof description === "string" ? JSON.parse(description) : description;\n        if (desc.contract !== MODEL_CONTRACT) {\n          throw new Error(`the description is of the contract ${desc.contract}, not ${MODEL_CONTRACT}`);\n        }\n        if (!(modelWasm instanceof WebAssembly.Module)) validateModelBytes(modelWasm);\n        const modelModule = await toModule(modelWasm, "model.wasm");\n        const history = WebAssembly.Module.customSections(modelModule, "sbmlsim.history");\n        const nDelays = desc.n_delays ?? 0;\n        if (history.length > 1 || history.length === 0 && nDelays !== 0) {\n          throw new Error("model.wasm history sites differ from its description");\n        }\n        if (history.length === 1) {\n          const info = new DataView(history[0]);\n          if (info.byteLength !== 8 || info.getUint32(0, true) !== 1 || info.getUint32(4, true) !== nDelays) {\n            throw new Error("model.wasm history metadata differs from its description");\n          }\n        }\n        checkModel(modelModule, mathlibModule);\n        const certificates = WebAssembly.Module.customSections(modelModule, "sbmlsim.roots");\n        const certificate = certificates.length === 1 && certificates[0].byteLength === 5 ? new DataView(certificates[0]) : null;\n        const certifiedAlgebraicCount = certificate?.getUint8(0) === 1 ? certificate.getUint32(1, true) : 0;\n        const memory = new WebAssembly.Memory({ initial: minimum, maximum: maxMemoryPages });\n        const wasi = wasiImports(engineModule, () => memory, out);\n        const math = await WebAssembly.instantiate(mathlibModule, {});\n        const model = await WebAssembly.instantiate(modelModule, {\n          env: { memory },\n          math: math.exports\n        });\n        let engineInstance;\n        try {\n          engineInstance = await WebAssembly.instantiate(engineModule, {\n            env: { memory },\n            model: withModelStubs(model.exports, desc),\n            [WASI]: wasi.imports\n          });\n        } catch (error) {\n          if (error instanceof WebAssembly.LinkError) {\n            throw new Error(`engine.wasm does not instantiate with the model: ${error.message}`);\n          }\n          throw error;\n        }\n        const instance = new Instance(engineInstance.exports, memory, wasi.calls, certifiedAlgebraicCount);\n        instance.description = desc;\n        if (engineInstance.exports._initialize) {\n          instance.guard(() => engineInstance.exports._initialize());\n        }\n        instance.initializeCalls = wasi.calls();\n        instance.load(descText, desc.id);\n        return instance;\n      }\n    };\n  }\n  var preparedStates = /* @__PURE__ */ new WeakMap();\n  var PreparedSimulation = class {\n    constructor(token, state) {\n      if (token !== preparedStates) throw new TypeError("use instance.prepare()");\n      preparedStates.set(this, state);\n    }\n    get nValues() {\n      return preparedStates.get(this).nValues;\n    }\n    close() {\n      const state = preparedStates.get(this);\n      if (state.closed) return;\n      state.closed = true;\n      state.instance.plans.delete(this);\n      if (!state.instance.trapped) state.instance.guard(() => state.instance.exports.engine_release_prepared(state.handle));\n    }\n  };\n  var Instance = class {\n    #certifiedAlgebraicCount;\n    constructor(exports, memory, calls, certifiedAlgebraicCount) {\n      this.exports = exports;\n      this.memory = memory;\n      this.calls = calls;\n      this.#certifiedAlgebraicCount = certifiedAlgebraicCount;\n      this.trapped = false;\n      this.encoder = new TextEncoder();\n      this.decoder = new TextDecoder();\n      this.inputPtr = 0;\n      this.inputCapacity = 0;\n      this.plans = /* @__PURE__ */ new Set();\n      this.generation = 0;\n    }\n    /** The number of calls of the engine into WASI since the instance was created. */\n    wasiCalls() {\n      return this.calls();\n    }\n    /** The size of the memory of the instance in bytes. */\n    memoryBytes() {\n      return this.memory.buffer.byteLength;\n    }\n    /**\n     * The statistics of the integrator of the last simulation: an object of the names of\n     * `STATS_NAMES` to numbers (`engine_stats_ptr`), the counts and, after them, the times and\n     * steps of the state of the solver.\n     */\n    stats() {\n      if (this.trapped) {\n        throw new EngineError("internal", "the instance trapped before and is not used again");\n      }\n      const ptr = this.guard(() => this.exports.engine_stats_ptr()) >>> 0;\n      const view = new DataView(this.memory.buffer, ptr, 8 * STATS_NAMES.length);\n      return Object.fromEntries(\n        STATS_NAMES.map((name, i) => [\n          name,\n          i < STATS_COUNTS ? Number(view.getBigUint64(8 * i, true)) : view.getFloat64(8 * i, true)\n        ])\n      );\n    }\n    /** The address of the output of the last call in the memory (aligned to 8). */\n    outputAddress() {\n      return this.exports.engine_output_ptr() >>> 0;\n    }\n    /**\n     * Simulates a request (an object of the contract `simulation/1` or its JSON text); gives\n     * `{ columns, nRows, values }`, the values a `Float64Array` of the rows, row major, and\n     * `rootGuard`, the state of the guard of the roots at the end, for a request which carried\n     * `root_guard`. The result does not depend on the simulations before. An error of the engine\n     * is an `EngineError`. Requests with sensitivity targets also return `sensitivities`,\n     * whose `parameters` are the target ids and whose `values` are an owned Float64Array\n     * in row, column, target order, even when the main table is borrowed.\n     *\n     * The values are a copy of the memory of the engine by default, which a caller owns and\n     * keeps. `{ borrow: true }` hands out the view of that memory instead, without a copy, which\n     * is the values of the result until the next call of the engine and then the values of\n     * another result or, after the memory grew, of nothing: a borrowed table carries\n     * `borrowed: true`, the `generation` it was read in, `valid()` and `copy()`, which refuses a\n     * stale view, and a caller which keeps its values past the next call copies them. `{ into:\n     * target }` reads them into a `Float64Array` of the caller, which reuses it across calls\n     * (5x the speed of the copy of a result of 3 MiB, since it allocates nothing); a `target`\n     * too small for the result is refused and a larger one is filled from the start, the table\n     * holding its first `nRows * columns.length` values.\n     */\n    simulate(request, { borrow = false, into = null } = {}) {\n      const code = this.call(this.exports.engine_simulate, jsonText(request));\n      const output = this.output({ borrow, into });\n      if (code === 0 && output.table) return output.table;\n      if (code === 1 && output.error) throw output.error;\n      throw new EngineError("internal", `engine_simulate returned ${code} with the output ${JSON.stringify(output.header)}`);\n    }\n    /**\n     * A stepper of the model (since 0.49.0): an instance of its own in the memory of this one,\n     * advanced from a given state one interval at a time, see `stepper.mjs`. `settings` are the\n     * settings of the integrator of `simulation/1`, every field left out at its default, `changes`\n     * the pre-initialization values of a request (an object, a `Map` or pairs of id and value).\n     */\n    stepper(options = {}) {\n      if (this.trapped) throw new EngineError("internal", "the instance trapped before and is not used again");\n      return createStepper(this, options);\n    }\n    /** Writes doubles into the input buffer of the engine and gives their address (aligned to 8). */\n    writeDoubles(values) {\n      const ptr = this.inputBuffer(values.length * 8);\n      const view = new DataView(this.memory.buffer, ptr, values.length * 8);\n      for (let i = 0; i < values.length; i += 1) view.setFloat64(i * 8, values[i], true);\n      return ptr;\n    }\n    /**\n     * The header and the values of the output of a call which answers a header with values behind\n     * it (the calls of a stepper), the values a new `Float64Array`; throws the error of an output of\n     * an error.\n     */\n    valuesOutput(code, name) {\n      const { header, error, read } = this.readOutput();\n      if (code !== 0) throw error ?? new EngineError("internal", `${name} returned ${code} without an error`);\n      if (error) throw error;\n      const n = read.available / 8;\n      if (!Number.isInteger(n)) throw new EngineError("internal", `the output of ${name} holds no whole doubles`);\n      return { header, values: read.doubles(n) };\n    }\n    /** Prepares fixed request structure once; varying IDs define the raw value order. */\n    prepare(request, { varying = [] } = {}) {\n      if (!["engine_prepare", "engine_simulate_prepared", "engine_release_prepared"].every((name) => typeof this.exports[name] === "function")) {\n        throw new UnsupportedError("this engine does not support prepared requests");\n      }\n      if (this.trapped) throw new EngineError("internal", "the instance trapped before and is not used again");\n      if (this.plans.size >= 32) throw new EngineError("request", "prepared request limit reached (32)");\n      const code = this.call(this.exports.engine_prepare, jsonText({ request: typeof request === "string" ? parseJson(request) : request, varying }));\n      const output = this.output();\n      if (code !== 0) throw output.error ?? new EngineError("internal", "engine_prepare failed without an error");\n      const { prepared: handle2, n_values: nValues } = output.header;\n      if (!Number.isInteger(handle2) || !Number.isSafeInteger(nValues) || nValues < 0) throw new EngineError("internal", "invalid prepared request output");\n      const plan = new PreparedSimulation(preparedStates, { instance: this, handle: handle2, nValues, closed: false });\n      this.plans.add(plan);\n      return plan;\n    }\n    /**\n     * Runs a prepared request. `point` is the point of a batch: its draws of distrib, its order\n     * of simultaneous events and the firings of a stochastic simulation come from the child\n     * seed `point` of the seed of the request (the seed itself for the point 0), so the points\n     * of a batch are independent replicates.\n     */\n    simulatePrepared(plan, values = [], point = 0) {\n      const state = preparedStates.get(plan);\n      if (!Number.isSafeInteger(point) || point < 0) throw new EngineError("request", `the point ${point} of a prepared request is no index`);\n      if (point !== 0 && typeof this.exports.engine_simulate_prepared_at !== "function") {\n        throw new UnsupportedError("this engine does not support the points of a prepared request");\n      }\n      if (!state || state.instance !== this || state.closed) throw new EngineError("request", "foreign or closed prepared request");\n      if (this.trapped) throw new EngineError("internal", "the instance trapped before and is not used again");\n      if (!Array.isArray(values) && !(values instanceof Float64Array) || values.length !== state.nValues || values.findIndex((value) => !Number.isFinite(value)) >= 0) {\n        throw new EngineError("request", `prepared request requires ${state.nValues} finite values`);\n      }\n      const ptr = this.inputBuffer(values.length * 8);\n      const view = new DataView(this.memory.buffer, ptr, values.length * 8);\n      for (let i = 0; i < values.length; i++) view.setFloat64(i * 8, values[i], true);\n      const code = this.guard(\n        () => point === 0 ? this.exports.engine_simulate_prepared(state.handle, ptr, values.length) : this.exports.engine_simulate_prepared_at(state.handle, BigInt(point), ptr, values.length)\n      );\n      const output = this.output();\n      if (code === 0 && output.table) return output.table;\n      if (output.error) throw output.error;\n      throw new EngineError("internal", "engine_simulate_prepared returned invalid output");\n    }\n    inputBuffer(length) {\n      if (length > this.inputCapacity) {\n        const capacity = Math.max(length, this.inputCapacity * 2, 256);\n        const ptr = this.guard(() => this.exports.engine_alloc(capacity)) >>> 0;\n        if (!ptr) throw new EngineError("internal", "engine_alloc found no memory for the input");\n        if (this.inputCapacity) this.guard(() => this.exports.engine_free(this.inputPtr, this.inputCapacity));\n        this.inputPtr = ptr;\n        this.inputCapacity = capacity;\n      }\n      return this.inputPtr;\n    }\n    /** Loads the description (`engine_load`). */\n    load(descText, id) {\n      const before = this.calls();\n      const code = this.call(this.exports.engine_load, descText);\n      if (code !== 0) {\n        const { error } = this.output();\n        const message = error?.kind === "load" ? error.detail : `engine_load failed: ${error?.message}`;\n        throw new Error(`the engine refuses the description of model ${id}: ${message}`);\n      }\n      if (this.#certifiedAlgebraicCount > 0 && typeof this.exports.engine_set_root_certificate === "function" && JSON.parse(descText).n_algebraic === this.#certifiedAlgebraicCount) {\n        this.guard(() => this.exports.engine_set_root_certificate(1));\n      }\n      this.loadCalls = this.calls() - before;\n    }\n    /** Calls `engine_load` or `engine_simulate` with `text` in a buffer of the engine. */\n    call(fn, text) {\n      if (this.trapped) {\n        throw new EngineError("internal", "the instance trapped before and is not used again");\n      }\n      const bytes = this.encoder.encode(text);\n      const ptr = this.inputBuffer(bytes.length);\n      new Uint8Array(this.memory.buffer, ptr, bytes.length).set(bytes);\n      this.generation += 1;\n      const code = this.guard(() => fn(ptr, bytes.length));\n      return code;\n    }\n    /**\n     * Runs a call of the engine; whatever it throws marks the instance and is an `EngineError`\n     * `internal` ([`trapError`]), as a trap of the wasmtime host, but `WasiExit`.\n     */\n    guard(call) {\n      try {\n        return call();\n      } catch (error) {\n        this.trapped = true;\n        if (error instanceof WasiExit) throw error;\n        let panic = null;\n        try {\n          const { error: e } = this.output();\n          if (e?.engineKind === "panic") panic = e.detail;\n        } catch {\n        }\n        throw trapError(error, panic);\n      }\n    }\n    /**\n     * The output of the last call: `{ header, table }` or `{ header, error }`. `borrow` gives\n     * the values as a view of the memory and `into` reads them into an array of the caller, see\n     * `simulate`; the table then carries `borrowed`, the `generation` it was read in and\n     * `valid()`, and a borrowed one `copy()`.\n     */\n    output({ borrow = false, into = null } = {}) {\n      if (borrow && into) throw new EngineError("request", "a result is borrowed or read into an array of the caller, not both");\n      const { header, error, read } = this.readOutput();\n      if (error) return { header, error };\n      if (header.prepared !== void 0) return { header };\n      const { columns, n_rows: nRows } = header;\n      const n = nRows * columns.length;\n      const targets = header.sensitivities ?? [];\n      const size = n * (1 + targets.length);\n      if (!Array.isArray(targets) || !Number.isSafeInteger(size) || 8 * size !== read.available) {\n        throw new EngineError(\n          "internal",\n          `the output of the engine does not hold ${nRows} rows of ${columns.length} columns`\n        );\n      }\n      const values = borrow ? read.view(n) : into ? read.into(into, n) : read.doubles(n);\n      const table = { columns, nRows, values };\n      if (targets.length) {\n        table.sensitivities = { parameters: targets, values: read.doubles(size - n, n) };\n      }\n      if (borrow) {\n        const generation = this.generation;\n        const instance = this;\n        table.borrowed = true;\n        table.generation = generation;\n        table.valid = () => instance.generation === generation;\n        table.copy = () => {\n          if (instance.generation !== generation) {\n            throw new EngineError("request", `the borrowed result of the generation ${generation} is stale, the engine is at ${instance.generation}; copy a result before the next call of the engine`);\n          }\n          return values.slice();\n        };\n      }\n      if (header.root_guard !== void 0) table.rootGuard = header.root_guard;\n      return { header, table };\n    }\n    /**\n     * The output of the last call, read once for every caller (`output`, `valuesOutput`): its\n     * header, the `EngineError` of a header of an error, and `read`, the bytes after the header\n     * (`available`) and the first `n` values behind the header, which the output being aligned to\n     * 8 makes a view of the memory, in three forms, all of them keeping the bits (NaN payloads\n     * too): `doubles(n)` a new `Float64Array` of its own (the view copied once, since the next\n     * call reuses the memory and growing it detaches every view of it), `into(target, n)` the\n     * values read into an array of the caller, which it reuses across calls (5x the speed of\n     * `doubles` for a result of 3 MiB, since it allocates nothing), and `view(n)` the view\n     * itself, which no copy at all: it is the values of the engine until the next call of it,\n     * see `simulate` and `Instance.generation`.\n     */\n    readOutput() {\n      const ptr = this.exports.engine_output_ptr() >>> 0;\n      const len = this.exports.engine_output_len() >>> 0;\n      const buffer = this.memory.buffer;\n      if (len < 4 || ptr + len > buffer.byteLength) {\n        throw new EngineError("internal", "the output of the engine is outside of the memory");\n      }\n      const view = new DataView(buffer, ptr, len);\n      const headerLength = view.getUint32(0, true);\n      if (4 + headerLength > len) {\n        throw new EngineError("internal", "the header of the output of the engine is cut off");\n      }\n      const header = JSON.parse(this.decoder.decode(new Uint8Array(buffer, ptr + 4, headerLength)));\n      let error = null;\n      if (header.error) {\n        const { kind, message, flag, time } = header.error;\n        const known = ["load", "request", "unsupported", "integration"];\n        error = known.includes(kind) ? new EngineError(kind, message, { flag, time }) : new EngineError("internal", kind === "panic" ? `engine.wasm panicked: ${message}` : `an error of the unknown kind ${kind}: ${message}`);\n        error.detail = message;\n        error.engineKind = kind;\n      }\n      const start = Math.min(4 + headerLength + 7 & ~7, len);\n      const read = {\n        available: len - start,\n        doubles(n, offset = 0) {\n          if (LITTLE_ENDIAN2) return new Float64Array(buffer, ptr + start + 8 * offset, n).slice();\n          const values = new Float64Array(n);\n          for (let i = 0; i < n; i += 1) values[i] = view.getFloat64(start + 8 * (i + offset), true);\n          return values;\n        },\n        view(n) {\n          if (!LITTLE_ENDIAN2) {\n            throw new EngineError("unsupported", "the memory of the engine is little endian, this host is not, so its values are read with a copy");\n          }\n          return new Float64Array(buffer, ptr + start, n);\n        },\n        into(target, n) {\n          if (target.length < n) {\n            throw new EngineError("request", `the array of ${target.length} values does not hold the ${n} values of the result`);\n          }\n          const values = target.length === n ? target : target.subarray(0, n);\n          if (LITTLE_ENDIAN2) values.set(new Float64Array(buffer, ptr + start, n));\n          else for (let i = 0; i < n; i += 1) values[i] = view.getFloat64(start + 8 * i, true);\n          return values;\n        }\n      };\n      return { header, error, read };\n    }\n  };\n  function trapError(error, panic = null) {\n    const what = error instanceof WebAssembly.RuntimeError ? "trapped" : `failed (${error?.name ?? "Error"})`;\n    const message = `engine.wasm ${what}: ${error?.message ?? String(error)}${panic ? ` (${panic})` : ""}`;\n    const mapped = new EngineError("internal", message);\n    mapped.cause = error;\n    return mapped;\n  }\n\n  // worker.mjs\n  var runtime = null;\n  var models = /* @__PURE__ */ new Map();\n  var post = null;\n  var queue = Promise.resolve();\n  function errorFields(error) {\n    const fields = { name: error?.name ?? "Error", message: error?.message ?? String(error) };\n    for (const name of ["kind", "detail", "flag", "time"]) {\n      if (error?.[name] !== void 0) fields[name] = error[name];\n    }\n    return fields;\n  }\n  async function instanceOf(key) {\n    const model = models.get(key);\n    if (!model) throw new Error(`the pool posted no model ${key} to this worker`);\n    if (!runtime) throw new Error("the pool posted no runtime to this worker");\n    if (!model.instance) model.instance = (await runtime).instantiate(model.module, model.description);\n    try {\n      return await model.instance;\n    } catch (error) {\n      model.instance = null;\n      throw error;\n    }\n  }\n  async function handle(message) {\n    switch (message.type) {\n      case "init":\n        runtime = createRuntime({ engine: message.engine, mathlib: message.mathlib, maxMemoryPages: message.maxMemoryPages });\n        runtime.catch(() => {\n        });\n        return;\n      case "model":\n        models.set(message.key, { module: message.module, description: message.description, instance: null, plans: /* @__PURE__ */ new Map(), definitions: /* @__PURE__ */ new Map() });\n        return;\n      case "releasePrepared": {\n        const model = models.get(message.key);\n        model?.plans.get(message.planId)?.close();\n        model?.plans.delete(message.planId);\n        model?.definitions.delete(message.planId);\n        return;\n      }\n      case "removeModel":\n        for (const plan of models.get(message.key)?.plans.values() ?? []) plan.close();\n        models.delete(message.key);\n        return;\n      case "prepare":\n      case "simulatePrepared":\n      case "simulate": {\n        let instance = null;\n        try {\n          instance = await instanceOf(message.key);\n          const model = models.get(message.key);\n          let plan;\n          if (message.type !== "simulate") {\n            if (message.request !== void 0) model.definitions.set(message.planId, { request: message.request, varying: message.varying });\n            plan = model.plans.get(message.planId);\n            if (!plan) {\n              const definition = model.definitions.get(message.planId);\n              if (!definition) throw new Error("missing prepared request definition");\n              plan = instance.prepare(definition.request, { varying: definition.varying });\n              model.plans.set(message.planId, plan);\n            }\n          }\n          if (message.type === "prepare") {\n            post({ type: "prepared", id: message.id, nValues: plan.nValues });\n            return;\n          }\n          const { columns, nRows, values, rootGuard, sensitivities } = plan ? instance.simulatePrepared(plan, message.values, message.point ?? 0) : instance.simulate(message.request);\n          const transfer = [values.buffer];\n          if (sensitivities) transfer.push(sensitivities.values.buffer);\n          post({ type: "result", id: message.id, columns, nRows, values, rootGuard, sensitivities }, transfer);\n        } catch (error) {\n          if (instance?.trapped) {\n            const model = models.get(message.key);\n            model.instance = null;\n            model.plans.clear();\n          }\n          post({ type: "error", id: message.id, error: errorFields(error) });\n        }\n        return;\n      }\n      default:\n        throw new Error(`a message of the unknown type ${message.type}`);\n    }\n  }\n  function receive(message) {\n    queue = queue.then(() => handle(message)).catch((error) => console.error("sbmlsim-core worker:", error));\n  }\n  if (typeof WorkerGlobalScope !== "undefined" && globalThis instanceof WorkerGlobalScope) {\n    post = (message, transfer = []) => globalThis.postMessage(message, transfer);\n    globalThis.addEventListener("message", (event) => receive(event.data));\n  } else {\n    const specifier = "node:worker_threads";\n    import(specifier).then(({ parentPort }) => {\n      if (!parentPort) throw new Error("worker.mjs runs as a Web Worker or as a worker thread of Node");\n      post = (message, transfer = []) => parentPort.postMessage(message, transfer);\n      parentPort.on("message", receive);\n    });\n  }\n})();\n';
  var ORIGIN = "https://sbmlsim-core.invalid";
  var BUNDLE_URL = `${ORIGIN}/bundle/bundle.json`;
  function blobWorkers(source = WORKER_SOURCE) {
    let url = null;
    return () => {
      if (typeof globalThis.Worker !== "function") throw new Error("this host has no Web Workers");
      url ??= URL.createObjectURL(new Blob([source], { type: "text/javascript" }));
      return new globalThis.Worker(url);
    };
  }
  function exactSeed(key, value) {
    if (key === "seed" && typeof value === "number" && !Number.isSafeInteger(value)) {
      throw new RangeError(
        `the bundle holds the seed ${value}, which is no integer below 2^53 and lost its digits to JSON.parse: give createInlineEndpoint the bundle as its JSON text`
      );
    }
    return value;
  }
  function respond(body, status = 200) {
    return new Response(body, { status });
  }
  function createInlineEndpoint({ bundle, files = {}, engine, mathlib, workers, createWorker = blobWorkers() }) {
    if (typeof bundle !== "string" && (bundle === null || typeof bundle !== "object")) {
      throw new Error("createInlineEndpoint needs the bundle as its JSON text or an object");
    }
    if (!engine || !mathlib) throw new Error("createInlineEndpoint needs the engine and the math library");
    const text2 = typeof bundle === "string" ? bundle : stringifyJson(bundle, exactSeed);
    const base = new URL(BUNDLE_URL);
    const load2 = async (url) => {
      const target = new URL(String(url), base);
      if (target.href === base.href) return respond(text2);
      const prefix = new URL("./", base).href;
      if (!target.href.startsWith(prefix)) return respond(`${target.href} is no file of the bundle`, 404);
      const file = files[decodeURIComponent(target.href.slice(prefix.length))];
      if (file === void 0) return respond(`${target.href} is no file of the bundle`, 404);
      return respond(file);
    };
    return createPanelEndpoint({
      bundle: BUNDLE_URL,
      runtime: { engine, mathlib },
      ...workers === void 0 ? {} : { workers },
      createWorker,
      fetch: load2
    });
  }
  return __toCommonJS(inline_exports);
})();
