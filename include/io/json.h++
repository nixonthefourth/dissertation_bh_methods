#ifndef MAIN_JSON_H
#define MAIN_JSON_H

#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

/// @brief Minimal, dependency-free JSON reader and writer for the experiment files
/// @details The experiment pipeline needs JSON in two directions:
///              - reading the experiment files (experiments/*.json) into a tree of values, and
///              - writing the resolved run description (<stem>_meta.json) that the Python plotter reads.
///          Only the standard JSON grammar (RFC 8259) is accepted: no comments, no trailing commas, no NaN.
///          Comments in experiment files are written as "_comment" keys instead, which the loader ignores.
///
///          A Value holds one of six types. Objects keep their keys in the order of the file and are
///          stored as two parallel arrays, keys and values (a small Structure of Arrays, like Object and
///          physics::Nodes), so that a duplicated key can be detected and the written file keeps the
///          order in which it was built.
namespace json {

    /// @brief The six JSON types
    enum class Type { null, boolean, number, string, array, object };

    /// @brief Name of a type as used in error messages ("number", "object", ...)
    std::string_view type_name(Type type);

    /// @brief Error raised for malformed JSON text, with the line and column of the problem
    class ParseError : public std::runtime_error {
        public:
            /// @param message Description of the problem
            /// @param line, column Position of the problem (both counted from 1)
            /// @param file Name of the file, if the text was read from one ("" otherwise)
            /// @details what() reads "file:line:column: message", the format compilers use, so that editors
            ///          such as CLion turn it into a link to the position.
            ParseError(const std::string& message, std::size_t line, std::size_t column, const std::string& file = "");
            std::string message;
            std::size_t line, column;
    };

    /// @brief Error raised when a value is used as the wrong type (e.g. as_number on a string)
    class TypeError : public std::runtime_error {
        public:
            using std::runtime_error::runtime_error;
    };

    /// @brief One JSON value: null, boolean, number, string, array or object
    class Value {
        public:
            /// @brief null
            Value() = default;
            Value(std::nullptr_t) {}
            Value(bool b) : type_(Type::boolean), boolean_(b) {}
            Value(double x) : type_(Type::number), number_(x) {}
            Value(int x) : type_(Type::number), number_(x), integer_(true) {}
            Value(std::size_t x) : type_(Type::number), number_(static_cast<double>(x)), integer_(true) {}
            Value(const char* s) : type_(Type::string), string_(s) {}
            Value(std::string s) : type_(Type::string), string_(std::move(s)) {}
            Value(std::string_view s) : type_(Type::string), string_(s) {}

            /// @brief An empty array, to be filled with push_back
            static Value array();

            /// @brief An empty object, to be filled with set
            static Value object();

            // Type queries
            [[nodiscard]] Type type() const { return type_; }
            [[nodiscard]] bool is_null() const { return type_ == Type::null; }
            [[nodiscard]] bool is_bool() const { return type_ == Type::boolean; }
            [[nodiscard]] bool is_number() const { return type_ == Type::number; }
            [[nodiscard]] bool is_string() const { return type_ == Type::string; }
            [[nodiscard]] bool is_array() const { return type_ == Type::array; }
            [[nodiscard]] bool is_object() const { return type_ == Type::object; }

            /// @brief True for a number written without a fraction or an exponent (3000, but not 3000.0 or 3e3)
            /// @details The loader uses this to accept only whole numbers for counts such as n_steps,
            ///          exactly like the notebook, which rejects 3000.0 for an integer parameter.
            [[nodiscard]] bool is_integer() const { return type_ == Type::number && integer_; }

            // Typed access; each throws TypeError if the value has a different type
            [[nodiscard]] bool as_bool() const;
            [[nodiscard]] double as_number() const;
            [[nodiscard]] const std::string& as_string() const;
            [[nodiscard]] const std::vector<Value>& as_array() const;

            /// @brief Number of elements of an array or of members of an object (0 for any other type)
            [[nodiscard]] std::size_t size() const;

            /// @brief Keys of an object, in order (throws TypeError if not an object)
            [[nodiscard]] const std::vector<std::string>& keys() const;

            /// @brief Member of an object by key, or nullptr if the key is absent (throws TypeError if not an object)
            [[nodiscard]] const Value* find(std::string_view key) const;

            /// @brief True if an object has the key
            [[nodiscard]] bool contains(std::string_view key) const { return find(key) != nullptr; }

            /// @brief Member of an object by key (throws std::out_of_range if absent)
            [[nodiscard]] const Value& at(std::string_view key) const;

            /// @brief Element of an array by index (throws std::out_of_range if out of bounds)
            [[nodiscard]] const Value& at(std::size_t i) const;

            /// @brief Sets a member of an object, replacing an existing one with the same key
            /// @return Returns *this, so that calls can be chained
            Value& set(std::string_view key, Value value);

            /// @brief Appends an element to an array
            Value& push_back(Value value);

        private:
            friend class Parser;

            Type type_ = Type::null;
            bool boolean_ = false;
            double number_ = 0.0;
            bool integer_ = false;
            std::string string_;
            std::vector<Value> elements_;           // array elements, or object values
            std::vector<std::string> keys_;         // object keys, parallel to elements_
    };

    /// @brief Parses JSON text
    /// @param text The complete document
    /// @details The whole text must be a single value, optionally surrounded by white space.
    ///          Duplicate keys in an object are rejected, since the later one would silently win.
    /// @throws ParseError with the line and column of the first problem
    /// @return Returns the root value
    Value parse(std::string_view text);

    /// @brief Reads and parses a JSON file
    /// @param path File to read
    /// @throws std::runtime_error if the file cannot be read, ParseError if it is not valid JSON
    ///         (the message then starts with the file name and the position, "file.json:12:5: ...")
    /// @return Returns the root value
    Value parse_file(const std::filesystem::path& path);

    /// @brief Serialises a value
    /// @param value The value to write
    /// @param indent Spaces per nesting level; 0 writes everything on one line
    /// @details Numbers are written in the shortest form that reads back to the same double, so nothing
    ///          is lost in the round trip to Python. NaN and infinities have no JSON form and are written
    ///          as null. Arrays that contain only numbers, strings, booleans or nulls are kept on one line.
    /// @return Returns the JSON text
    std::string dump(const Value& value, int indent = 2);

    /// @brief Writes a value to a file (missing parent folders are created, an existing file is overwritten)
    /// @throws std::runtime_error if the file cannot be written
    void write_file(const Value& value, const std::filesystem::path& path, int indent = 2);
}

#endif //MAIN_JSON_H
