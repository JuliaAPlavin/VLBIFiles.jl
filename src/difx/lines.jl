# Line layer of the DiFX job text files (`.input`, `.calc`, `.im`): `KEY: value` lines consumed strictly in the
# order the DiFX writers emit them.

"""
    DifxLines(path)

Cursor over the lines of an ASCII DiFX `KEY: value` file without `\\r`. Keys and values are split and stripped
as difxio `parserow` does; lines starting with `@` are comments, skipped as mpifxcorr `getinputline` does.
"""
mutable struct DifxLines
    const path::String
    const lines::Vector{SubString{String}}
    pos::Int  # next unread line
end

function DifxLines(path::AbstractString)
    lines = split(read(path, String), '\n')
    isempty(last(lines)) && pop!(lines)  # after the final newline
    for (i, line) in pairs(lines)
        isascii(line) || _fail(path, i, "non-ASCII or invalid UTF-8 byte")
        '\r' in line && _fail(path, i, "carriage return")
    end
    DifxLines(path, lines, 1)
end

_fail(path::AbstractString, lineno::Integer, msg) = error("$path:$lineno: $msg")
_fail(r::DifxLines, lineno::Integer, msg) = _fail(r.path, lineno, msg)

# what difxio `parserow` strips around keys and values
_isblank(c::AbstractChar) = c <= ' '

_skip!(pred, r::DifxLines) = r.pos = something(findnext(!pred, r.lines, r.pos), length(r.lines) + 1)
_iscomment(line) = startswith(line, '@')
_skip_comments!(r::DifxLines) = _skip!(_iscomment, r)
_skip_empty!(r::DifxLines) = _skip!(line -> isempty(line) || _iscomment(line), r)

"""
    _peek(r::DifxLines) -> (; lineno, key, value) or nothing

The next non-comment line without consuming it; `value` is `nothing` for a line without `:`.
"""
function _peek(r::DifxLines)
    _skip_comments!(r)
    r.pos > length(r.lines) && return nothing
    line = r.lines[r.pos]
    colon = findfirst(==(':'), line)
    isnothing(colon) && return (; lineno=r.pos, key=rstrip(_isblank, line), value=nothing)
    (; lineno=r.pos, key=rstrip(_isblank, @view(line[begin:colon-1])), value=strip(_isblank, @view(line[colon+1:end])))
end

# a key, or a tuple of accepted spellings
_matches(key::AbstractString, k) = k == key
_matches(keys::Tuple, k) = k ∈ keys

"""
    _take!(r::DifxLines, key, T=String; check) -> T

Consume the next line, which must have `key`, and parse its value as `T`. `check(value)` returns `nothing` or
the reason the value is unacceptable.
"""
function _take!(r::DifxLines, key, T=String; check=Returns(nothing))
    l = _peek(r)
    isnothing(l) && _fail(r, length(r.lines) + 1, "file ends where key `$key` is expected")
    _consume!(r, l, key, T, check)
end

"Like `_take!` when the next line has `key`; otherwise `nothing`, consuming nothing."
function _take_optional!(r::DifxLines, key, T=String; check=Returns(nothing))
    l = _peek(r)
    isnothing(l) || !_matches(key, l.key) ? nothing : _consume!(r, l, key, T, check)
end

function _consume!(r::DifxLines, l, key, T, check)
    _matches(key, l.key) || _fail(r, l.lineno, "expected key `$key`, found `$(l.key)`")
    isnothing(l.value) && _fail(r, l.lineno, "key `$(l.key)` is not followed by `:`")
    r.pos = l.lineno + 1
    value = _tryparse_value(T, l.value)
    isnothing(value) && _fail(r, l.lineno, "cannot parse the value `$(l.value)` of key `$(l.key)`")
    msg = check(value)
    isnothing(msg) || _fail(r, l.lineno, "key `$(l.key)` $msg")
    value
end

# value checks for `_take!`
_index_in(n::Integer) = i -> 0 <= i < n ? nothing : "is $i, outside the 0-based range of $n entries"
_one_of(choices) = c -> c ∈ choices ? nothing : "has the value `$c`, expected one of `$choices`"
_length(n::Integer) = v -> length(v) == n ? nothing : "has $(length(v)) values, expected $n"

_count!(r::DifxLines, key) = _take!(r, key, Int; check = n -> n >= 0 ? nothing : "is a negative count")

"Consume empty lines and comments, then the section header line `header`."
function _take_header!(r::DifxLines, header::AbstractString)
    _skip_empty!(r)
    r.pos > length(r.lines) && _fail(r, r.pos, "file ends where section header `$header` is expected")
    r.lines[r.pos] == header || _fail(r, r.pos, "expected section header `$header`, found `$(r.lines[r.pos])`")
    r.pos += 1
    nothing
end

"Require that only comments are left."
function _finish!(r::DifxLines)
    _skip_comments!(r)
    r.pos <= length(r.lines) && _fail(r, r.pos, "unexpected line `$(r.lines[r.pos])` after the end of the content")
    nothing
end

# START YEAR … START SECOND of `.calc` and `.im` (difxio `writeDifxDateLines`)
_take_start!(r::DifxLines) = DateTime(_take!(r, "START YEAR", Int), _take!(r, "START MONTH", Int), _take!(r, "START DAY", Int),
    _take!(r, "START HOUR", Int), _take!(r, "START MINUTE", Int), _take!(r, "START SECOND", Int))

# Value grammars: what the DiFX writers print.

_tryparse_value(::Type{String}, s) = String(s)

# `%d`: optional `-` and digits, in the C `int` range; stricter than the readers' `atoi`
function _tryparse_value(::Type{Int}, s)
    occursin(r"^-?[0-9]+$", s) || return nothing
    v = tryparse(Int, s)
    !isnothing(v) && typemin(Int32) <= v <= typemax(Int32) ? v : nothing
end

# `%f`/`%e`/`%g`: these characters exclude hex floats, inf, nan and blanks, and `tryparse` rejects out-of-range
# values, so the result is always a finite decimal number
_tryparse_value(::Type{Float64}, s) = all(∈("0123456789+-.eE"), s) ? tryparse(Float64, s) : nothing

function _tryparse_floats(tokens)
    all(t -> !isnothing(_tryparse_value(Float64, t)), tokens) || return nothing
    map(t -> something(_tryparse_value(Float64, t)), tokens)
end

# whitespace-separated numbers, as polynomial rows are written
_tryparse_value(::Type{Vector{Float64}}, s) = _tryparse_floats(split(s))

# difxio writes booleans as exactly TRUE or FALSE
_tryparse_value(::Type{Bool}, s) = s == "TRUE" ? true : s == "FALSE" ? false : nothing
_tryparse_value(::Type{Char}, s) = length(s) == 1 ? only(s) : nothing

# a quantity in the unit the key names
function _tryparse_value(::Type{Q}, s) where {Q<:Quantity}
    v = _tryparse_value(Unitful.numtype(Q), s)
    isnothing(v) ? nothing : v * unit(Q)
end

# concrete type of a StructArray table with `T` rows, for use as a struct field type
_table_type(::Type{T}, N::Integer=1) where {T} = typeof(StructArray(Array{T,N}(undef, ntuple(_ -> 0, N))))
