//
// Created by Mykyta Khomiakov on 04/12/2026.
//

#include "io/json.h++"

#include <cmath>
#include <cstdlib>
#include <format>
#include <fstream>
#include <iterator>

namespace json {

    /// @brief Name of a type
    std::string_view type_name(Type type) {
        switch (type) {
            case Type::null: return "null";
            case Type::boolean: return "boolean";
            case Type::number: return "number";
            case Type::string: return "string";
            case Type::array: return "array";
            case Type::object: return "object";
        }
        return "unknown";
    }

    /// @brief Error raised for corrupt JSON text
    /// @param message Description of the problem
    /// @param line, column Position of the problem starting from 1
    /// @param file Name of the file, if the text was read from one ("" otherwise)
    ParseError::ParseError(const std::string& message, std::size_t line, std::size_t column, const std::string& file)
        : std::runtime_error(file.empty() ? std::format("{}:{}: {}", line, column, message)
                                          : std::format("{}:{}:{}: invalid JSON: {}", file, line, column, message)),
          message(message), line(line), column(column) {}

    // Value

    /// @brief An empty array, to be filled with push_back
    Value Value::array() {
        Value v;
        v.type_ = Type::array;
        return v;
    }

    /// @brief An empty object, to be filled with set
    Value Value::object() {
        Value v;
        v.type_ = Type::object;
        return v;
    }

    /// @brief Throws TypeError if not of the expected type
    static void expect(const Value& v, Type expected) {
        if (v.type() != expected) {
            throw TypeError(std::format("expected a JSON {}, got {}", type_name(expected), type_name(v.type())));
        }
    }

    // Typed access where each throws TypeError if the value has a different type
    bool Value::as_bool() const {
        expect(*this, Type::boolean);
        return boolean_;
    }

    double Value::as_number() const {
        expect(*this, Type::number);
        return number_;
    }

    const std::string& Value::as_string() const {
        expect(*this, Type::string);
        return string_;
    }

    const std::vector<Value>& Value::as_array() const {
        expect(*this, Type::array);
        return elements_;
    }

    /// @brief Number of elements of an array or of members of an object (0 for any other type of course)
    std::size_t Value::size() const {
        return (type_ == Type::array || type_ == Type::object) ? elements_.size() : 0;
    }

    /// @brief Keys of an object (throws TypeError if not an object)
    const std::vector<std::string>& Value::keys() const {
        expect(*this, Type::object);
        return keys_;
    }

    /// @brief Member of an object by key, or nullptr if the key is absent (throws TypeError if not an object)
    const Value* Value::find(std::string_view key) const {
        expect(*this, Type::object);
        for (std::size_t k = 0; k < keys_.size(); ++k) {
            if (keys_[k] == key) {
                return &elements_[k];
            }
        }
        return nullptr;
    }

    /// @brief Member of an object by key (throws std::out_of_range if absent)
    const Value& Value::at(std::string_view key) const {
        const Value* v = find(key);
        if (v == nullptr) {
            throw std::out_of_range(std::format("JSON object has no key \"{}\"", key));
        }
        return *v;
    }

    /// @brief Element of an array by index (throws std::out_of_range if out of bounds)
    const Value& Value::at(std::size_t i) const {
        expect(*this, Type::array);
        if (i >= elements_.size()) {
            throw std::out_of_range(std::format("JSON array index {} out of range (size {})", i, elements_.size()));
        }
        return elements_[i];
    }

    /// @brief Sets a member of an object, replacing an existing one with the same key
    /// @return Returns *this, so that the calls can be chained
    Value& Value::set(std::string_view key, Value value) {
        expect(*this, Type::object);
        for (std::size_t k = 0; k < keys_.size(); ++k) {
            if (keys_[k] == key) {
                elements_[k] = std::move(value);
                return *this;
            }
        }
        keys_.emplace_back(key);
        elements_.push_back(std::move(value));
        return *this;
    }

    /// @brief Appends an element to an array
    Value& Value::push_back(Value value) {
        expect(*this, Type::array);
        elements_.push_back(std::move(value));
        return *this;
    }

    // Parser

    /// @brief Recursive parser
    class Parser {
        public:
            explicit Parser(std::string_view text) : text_(text) {}

            Value document() {
                skip_space();
                Value v = value(0);
                skip_space();
                if (pos_ != text_.size()) {
                    fail("unexpected text after the end of the document");
                }
                return v;
            }

        private:
            /// @brief Nesting limit to prevent stack overflow issues
            static constexpr int max_nesting = 256;

            std::string_view text_;
            std::size_t pos_ = 0;

            [[noreturn]] void fail(const std::string& message) const {
                std::size_t line = 1, column = 1;
                for (std::size_t i = 0; i < pos_ && i < text_.size(); ++i) {
                    if (text_[i] == '\n') {
                        ++line;
                        column = 1;
                    } else {
                        ++column;
                    }
                }
                throw ParseError(message, line, column);
            }

            [[nodiscard]] bool at_end() const { return pos_ >= text_.size(); }
            [[nodiscard]] char peek() const { return at_end() ? '\0' : text_[pos_]; }

            void skip_space() {
                while (!at_end() && (peek() == ' ' || peek() == '\t' || peek() == '\n' || peek() == '\r')) {
                    ++pos_;
                }
            }

            void expect_char(char c) {
                if (peek() == '/' && c != '/') {
                    fail("comments are not valid JSON (use a \"_comment\" key instead)");
                }
                if (peek() != c) {
                    fail(at_end() ? std::format("expected '{}' but the file ended", c)
                                  : std::format("expected '{}' but found '{}'", c, peek()));
                }
                ++pos_;
            }

            void literal(std::string_view word) {
                if (text_.substr(pos_, word.size()) != word) {
                    fail(std::format("invalid literal (expected \"{}\")", word));
                }
                pos_ += word.size();
            }

            Value value(int depth) {
                if (depth > max_nesting) {
                    fail("nesting too deep");
                }
                switch (peek()) {
                    case '{': return object(depth);
                    case '[': return array(depth);
                    case '"': return Value(string());
                    case 't': literal("true"); return Value(true);
                    case 'f': literal("false"); return Value(false);
                    case 'n': literal("null"); return Value(nullptr);
                    default:
                        if (peek() == '-' || (peek() >= '0' && peek() <= '9')) {
                            return number();
                        }
                        if (at_end()) {
                            fail("unexpected end of the file, a value was expected");
                        }
                        if (peek() == '/') {
                            fail("comments are not valid JSON (use a \"_comment\" key instead)");
                        }
                        fail(std::format("unexpected character '{}' (NaN, Infinity and unquoted text are not valid JSON)", peek()));
                }
            }

            Value object(int depth) {
                expect_char('{');
                Value obj = Value::object();
                skip_space();
                if (peek() == '}') {
                    ++pos_;
                    return obj;
                }
                while (true) {
                    skip_space();
                    if (peek() == '/') {
                        fail("comments are not valid JSON (use a \"_comment\" key instead)");
                    }
                    if (peek() != '"') {
                        fail("expected a key in double quotes (trailing commas are not valid JSON)");
                    }
                    const std::size_t key_pos = pos_;
                    std::string key = string();
                    if (obj.find(key) != nullptr) {
                        pos_ = key_pos;
                        fail(std::format("duplicate key \"{}\"", key));
                    }
                    skip_space();
                    expect_char(':');
                    skip_space();
                    obj.keys_.push_back(std::move(key));
                    obj.elements_.push_back(value(depth + 1));
                    skip_space();
                    if (peek() == ',') {
                        ++pos_;
                        continue;
                    }
                    expect_char('}');
                    return obj;
                }
            }

            Value array(int depth) {
                expect_char('[');
                Value arr = Value::array();
                skip_space();
                if (peek() == ']') {
                    ++pos_;
                    return arr;
                }
                while (true) {
                    skip_space();
                    if (peek() == ']') {
                        fail("trailing comma in an array is not valid JSON");
                    }
                    arr.elements_.push_back(value(depth + 1));
                    skip_space();
                    if (peek() == ',') {
                        ++pos_;
                        continue;
                    }
                    expect_char(']');
                    return arr;
                }
            }

            /// @brief Four hexadecimal digits of \u escape
            unsigned hex4() {
                unsigned code = 0;
                for (int k = 0; k < 4; ++k) {
                    const char c = peek();
                    code <<= 4;
                    if (c >= '0' && c <= '9') code |= static_cast<unsigned>(c - '0');
                    else if (c >= 'a' && c <= 'f') code |= static_cast<unsigned>(c - 'a' + 10);
                    else if (c >= 'A' && c <= 'F') code |= static_cast<unsigned>(c - 'A' + 10);
                    else fail("invalid \\u escape (four hexadecimal digits expected)");
                    ++pos_;
                }
                return code;
            }

            /// @brief Appends a Unicode code point to s as UTF-8
            static void append_utf8(std::string& s, unsigned cp) {
                if (cp < 0x80) {
                    s += static_cast<char>(cp);
                } else if (cp < 0x800) {
                    s += static_cast<char>(0xC0 | (cp >> 6));
                    s += static_cast<char>(0x80 | (cp & 0x3F));
                } else if (cp < 0x10000) {
                    s += static_cast<char>(0xE0 | (cp >> 12));
                    s += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
                    s += static_cast<char>(0x80 | (cp & 0x3F));
                } else {
                    s += static_cast<char>(0xF0 | (cp >> 18));
                    s += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
                    s += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
                    s += static_cast<char>(0x80 | (cp & 0x3F));
                }
            }

            std::string string() {
                expect_char('"');
                std::string s;
                while (true) {
                    if (at_end()) {
                        fail("unterminated string");
                    }
                    const char c = text_[pos_++];
                    if (c == '"') {
                        return s;
                    }
                    if (static_cast<unsigned char>(c) < 0x20) {
                        --pos_;
                        fail("control character inside a string (write line breaks as \\n)");
                    }
                    if (c != '\\') {
                        s += c;     // UTF-8 bytes are copied through unchanged
                        continue;
                    }
                    const char esc = peek();
                    ++pos_;
                    switch (esc) {
                        case '"': s += '"'; break;
                        case '\\': s += '\\'; break;
                        case '/': s += '/'; break;
                        case 'b': s += '\b'; break;
                        case 'f': s += '\f'; break;
                        case 'n': s += '\n'; break;
                        case 'r': s += '\r'; break;
                        case 't': s += '\t'; break;
                        case 'u': {
                            unsigned cp = hex4();
                            // A surrogate pair encodes one code point above U+FFFF
                            if (cp >= 0xD800 && cp <= 0xDBFF && text_.substr(pos_, 2) == "\\u") {
                                pos_ += 2;
                                const unsigned low = hex4();
                                if (low < 0xDC00 || low > 0xDFFF) {
                                    fail("invalid surrogate pair in a \\u escape");
                                }
                                cp = 0x10000 + ((cp - 0xD800) << 10) + (low - 0xDC00);
                            }
                            append_utf8(s, cp);
                            break;
                        }
                        default:
                            --pos_;
                            fail(std::format("invalid escape sequence '\\{}'", esc));
                    }
                }
            }

            Value number() {
                // Validate the JSON number grammar: -?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?
                const std::size_t start = pos_;
                bool integer = true;
                auto digits = [this]() {
                    const std::size_t from = pos_;
                    while (peek() >= '0' && peek() <= '9') ++pos_;
                    return pos_ - from;
                };

                if (peek() == '-') ++pos_;
                if (peek() == '0') {
                    ++pos_;
                    if (peek() >= '0' && peek() <= '9') {
                        fail("numbers must not have leading zeros");
                    }
                } else if (digits() == 0) {
                    fail("invalid number");
                }
                if (peek() == '.') {
                    ++pos_;
                    integer = false;
                    if (digits() == 0) fail("invalid number: digits expected after the decimal point");
                }
                if (peek() == 'e' || peek() == 'E') {
                    ++pos_;
                    integer = false;
                    if (peek() == '+' || peek() == '-') ++pos_;
                    if (digits() == 0) fail("invalid number: digits expected in the exponent");
                }

                // strtod needs a terminated string. The program never changes the C locale, so the
                // decimal point is always '.'.
                const std::string token(text_.substr(start, pos_ - start));
                const double x = std::strtod(token.c_str(), nullptr);
                if (!std::isfinite(x)) {
                    pos_ = start;
                    fail(std::format("number {} is out of the range of a double", token));
                }

                Value v(x);
                v.integer_ = integer;
                return v;
            }
    };

    /// @brief Parses JSON text
    /// @param text The complete document
    /// @throws ParseError with the line and column of the first problem
    /// @return Returns the root value
    Value parse(std::string_view text) {
        return Parser(text).document();
    }

    /// @brief Reads and parses a JSON file
    /// @param path File to read
    /// @return Returns the root value
    Value parse_file(const std::filesystem::path& path) {
        std::ifstream file(path, std::ios::in | std::ios::binary);
        if (!file) {
            throw std::runtime_error(std::format("cannot open \"{}\" for reading", path.string()));
        }
        const std::string text{std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
        try {
            return parse(text);
        } catch (const ParseError& e) {
            throw ParseError(e.message, e.line, e.column, path.string());
        }
    }

    // Writer

    static void write_string(std::string& out, std::string_view s) {
        out += '"';
        for (const char c : s) {
            switch (c) {
                case '"': out += "\\\""; break;
                case '\\': out += "\\\\"; break;
                case '\b': out += "\\b"; break;
                case '\f': out += "\\f"; break;
                case '\n': out += "\\n"; break;
                case '\r': out += "\\r"; break;
                case '\t': out += "\\t"; break;
                default:
                    if (static_cast<unsigned char>(c) < 0x20) {
                        std::format_to(std::back_inserter(out), "\\u{:04x}", static_cast<unsigned>(c));
                    } else {
                        out += c;
                    }
            }
        }
        out += '"';
    }

    static void write_number(std::string& out, const Value& v) {
        const double x = v.as_number();
        if (!std::isfinite(x)) {
            out += "null";
        } else if (v.is_integer() && std::abs(x) < 9.007199254740992e15) {
            std::format_to(std::back_inserter(out), "{}", static_cast<long long>(x));
        } else {
            const std::size_t start = out.size();
            std::format_to(std::back_inserter(out), "{}", x);
            // A whole number that was written as a fraction stays like that, hence Python reads it
            // back as a float and error messages show the value as it was truly written
            if (out.find_first_of(".eEn", start) == std::string::npos) {
                out += ".0";
            }
        }
    }


    /// @brief True if v is an array of scalars only, which is written on one line
    static bool is_flat_array(const Value& v) {
        for (const Value& e : v.as_array()) {
            if (e.is_array() || e.is_object()) {
                return false;
            }
        }
        return true;
    }

    static void write_value(std::string& out, const Value& v, int indent, int level) {
        const auto newline = [&](int lvl) {
            if (indent > 0) {
                out += '\n';
                out.append(static_cast<std::size_t>(indent * lvl), ' ');
            }
        };
        const char* separator = indent > 0 ? ": " : ":";

        switch (v.type()) {
            case Type::null: out += "null"; break;
            case Type::boolean: out += v.as_bool() ? "true" : "false"; break;
            case Type::number: write_number(out, v); break;
            case Type::string: write_string(out, v.as_string()); break;
            case Type::array: {
                const auto& elements = v.as_array();
                if (elements.empty()) {
                    out += "[]";
                    break;
                }
                const bool flat = indent == 0 || is_flat_array(v);
                out += '[';
                for (std::size_t i = 0; i < elements.size(); ++i) {
                    if (i > 0) out += flat && indent > 0 ? ", " : ",";
                    if (!flat) newline(level + 1);
                    write_value(out, elements[i], indent, level + 1);
                }
                if (!flat) newline(level);
                out += ']';
                break;
            }
            case Type::object: {
                const auto& keys = v.keys();
                if (keys.empty()) {
                    out += "{}";
                    break;
                }
                out += '{';
                for (std::size_t k = 0; k < keys.size(); ++k) {
                    if (k > 0) out += ',';
                    newline(level + 1);
                    write_string(out, keys[k]);
                    out += separator;
                    write_value(out, *v.find(keys[k]), indent, level + 1);
                }
                newline(level);
                out += '}';
                break;
            }
        }
    }

    /// @brief Serialises a value
    /// @param value The value to write
    /// @param indent Spaces per nesting level; 0 writes everything on one line
    /// @return Returns the JSON text
    std::string dump(const Value& value, int indent) {
        std::string out;
        write_value(out, value, indent, 0);
        return out;
    }

    /// @brief Writes a value to a file (missing parent folders are created, an existing file is overwritten)
    /// @throws std::runtime_error if the file cannot be written
    void write_file(const Value& value, const std::filesystem::path& path, int indent) {
        if (path.has_parent_path()) {
            std::filesystem::create_directories(path.parent_path());
        }
        std::ofstream file(path, std::ios::out | std::ios::trunc | std::ios::binary);
        if (!file) {
            throw std::runtime_error(std::format("cannot open \"{}\" for writing", path.string()));
        }
        const std::string text = dump(value, indent) + '\n';
        file.write(text.data(), static_cast<std::streamsize>(text.size()));
        file.flush();
        if (!file) {
            throw std::runtime_error(std::format("writing \"{}\" failed", path.string()));
        }
    }
}
