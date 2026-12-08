// Literally just a class for reading TSVs and turning them
//		into a basic matrix/dataframe thing
//
// Expected layout: first column holds row names, first line holds column names.
// The header may omit the corner cell (R's write.table style) or include it.
#pragma once

#include <vector>
#include <string>
#include <stdexcept>
#include <sstream>
#include <fstream>

//////////////////////////////////////
template <typename type>
class TSV {

public:

	// File
	std::string filename;

	// Data
	std::vector<std::string> row_names;
	std::vector<std::string> col_names;
	std::vector<std::vector<type>> data;

	// Stats
	int cols = 0;
	int rows = 0;
	size_t size = 0;
	size_t bytes = 0;

	// Empty
	TSV() {};

	// Proper constructor
	TSV(std::string _filename) : filename(_filename) {}

	void read_delim(const char del) {

		std::ifstream f(filename);
		if (!f.is_open()) throw std::runtime_error("[ ERROR: Could not open file: " + filename + " ]");

		// Read in column header
		std::string line;
		if (!std::getline(f, line)) throw std::runtime_error("[ ERROR: Empty file: " + filename + " ]");
		strip_cr(line);
		col_names = split(line, del);

		// Read in data, checking every line has a row name + one value per column
		bool header_checked = false;
		size_t line_no = 1;
		while (std::getline(f, line)) {
			line_no++;
			strip_cr(line);
			if (line.empty()) continue;

			std::vector<std::string> fields = split(line, del);

			// If the header includes a corner cell, it's as long as a data line: drop it
			if (!header_checked) {
				if (!col_names.empty() && fields.size() == col_names.size()) {
					col_names.erase(col_names.begin());
				}
				header_checked = true;
			}

			if (fields.size() != col_names.size() + 1) {
				throw std::runtime_error("[ ERROR: " + filename + " line " + std::to_string(line_no) +
				                         ": expected " + std::to_string(col_names.size() + 1) +
				                         " fields, found " + std::to_string(fields.size()) + " ]");
			}

			row_names.push_back(fields[0]);
			std::vector<type> row;
			row.reserve(col_names.size());
			for (size_t i = 1; i < fields.size(); i++) {
				row.push_back(parse_value(fields[i], line_no));
			}
			data.push_back(std::move(row));
		}

		// Collect Stats
		cols = col_names.size();
		rows = row_names.size();
		size = (size_t)cols * rows;
		bytes = size * sizeof(type);

		if (rows == 0 || cols == 0) throw std::runtime_error("[ ERROR: No data in file: " + filename + " ]");
	}

	// Transpose Matrix
	void transpose() {

		std::vector<std::vector<type>> transposed(cols, std::vector<type>(rows));
		for (int i = 0; i < rows; i++) {
			for (int j = 0; j < cols; j++) {
				transposed[j][i] = data[i][j];
			}
		}
		data.swap(transposed);
		row_names.swap(col_names);

		// Swap dimensions
		std::swap(rows, cols);
	}

	// Flatten table into caller-provided memory, column major (rows x cols, ld = rows)
	void flatten_into(type *mat) const {
		for (int c = 0; c < cols; c++) {
			for (int r = 0; r < rows; r++) {
				mat[(size_t)c * rows + r] = data[r][c];
			}
		}
	}

	// Flatten out table into a new matrix, column major (caller delete[]s it)
	type* flatten() const {
		type *mat = new type[size];
		flatten_into(mat);
		return mat;
	}

	// Release the parsed values (names and dimensions are kept)
	void clear_data() {
		std::vector<std::vector<type>>().swap(data);
	}

private:

	static void strip_cr(std::string &s) {
		if (!s.empty() && s.back() == '\r') s.pop_back();
	}

	static std::vector<std::string> split(const std::string &line, const char del) {
		std::vector<std::string> out;
		std::stringstream ss(line);
		std::string field;
		while (std::getline(ss, field, del)) { out.push_back(field); }
		return out;
	}

	type parse_value(const std::string &field, const size_t line_no) const {
		std::stringstream ss(field);
		type val;
		if (!(ss >> val) || !(ss >> std::ws).eof()) {
			throw std::runtime_error("[ ERROR: " + filename + " line " + std::to_string(line_no) +
			                         ": invalid value '" + field + "' ]");
		}
		return val;
	}
};
