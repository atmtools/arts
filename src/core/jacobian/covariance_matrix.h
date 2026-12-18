/*!
  \file   covariance_matrix.h
  \author Simon Pfreundschuh <simon.pfreundschuh@chalmers.se>
  \date   2017-06-19

  \brief  Header files of CovarianceMatrix class.

  Notes:

  Defines the CovarianceMatrix class which implements the specific structure of
  covariance matrices and their inverse.

*/

#ifndef covariance_matrix_h
#define covariance_matrix_h

#include <matpack.h>
#include <mystring.h>
#include <xml.h>

#include <iosfwd>
#include <memory>
#include <optional>
#include <utility>

class CovarianceMatrix;
struct CovarianceSolveCache;
struct CovariancePreparation;

//------------------------------------------------------------------------------
// Type Aliases
//------------------------------------------------------------------------------

using IndexPair = std::pair<Index, Index>;

class BlockMatrix {
 public:
  using variant_t = std::variant<std::shared_ptr<Matrix>, std::shared_ptr<Sparse>>;

  variant_t data;

  BlockMatrix();
  BlockMatrix(const BlockMatrix &);
  BlockMatrix(BlockMatrix &&) noexcept;
  BlockMatrix &operator=(const BlockMatrix &);
  BlockMatrix &operator=(BlockMatrix &&) noexcept;

  BlockMatrix(std::shared_ptr<Matrix> dense);
  BlockMatrix(std::shared_ptr<Sparse> sparse);
  BlockMatrix(const Matrix &dense);
  BlockMatrix(const Sparse &sparse);

  BlockMatrix &operator=(std::shared_ptr<Matrix> dense);

  BlockMatrix &operator=(std::shared_ptr<Sparse> sparse);

  BlockMatrix &operator=(const Matrix &dense);

  BlockMatrix &operator=(const Sparse &sparse);

  [[nodiscard]] bool not_null() const;

  [[nodiscard]] bool is_dense() const;

  [[nodiscard]] bool is_sparse() const;

  [[nodiscard]] Matrix &dense();

  [[nodiscard]] const Matrix &dense() const;

  [[nodiscard]] Sparse &sparse();

  [[nodiscard]] const Sparse &sparse() const;

  [[nodiscard]] Vector diagonal() const;

  [[nodiscard]] Index ncols() const;

  [[nodiscard]] Index nrows() const;

  void multiply_left(StridedMatrixView out, StridedConstMatrixView rhs) const;
  void multiply_left(StridedVectorView out, StridedConstVectorView rhs) const;
  void multiply_right(StridedMatrixView out, StridedConstMatrixView lhs) const;

  [[nodiscard]] bool is_finite() const;
  [[nodiscard]] bool is_identity() const;

  friend std::ostream &operator<<(std::ostream &os, const BlockMatrix &m);

  [[nodiscard]] std::array<Index, 2> shape() const;
};

//------------------------------------------------------------------------------
// Block
//------------------------------------------------------------------------------
/*! A block in a covariance matrix.
 *
 * A block in a covariance matrix represents a correlation between two retrieval
 * quantities. Each block holds a pointer to either a dense matrix of type
 * Matrix or type Sparse. In addition to this it holds to two block
 * indices i and j and two range objects that  describe the position of the block
 * in terms of the rows and columns of blocks in the matrix and the row and
 * columns of elements, respectively.
*/
class Block {
 public:
  /*
     * Create a correlation block from given row_range, column_range and shared_ptr
     * to a dense matrix.
     *
     * @param row_range The range of element-rows covered by the block
     * @param column_range The range of element-column covered by the block
     * @param indices The pair of block-indices that identifies the block in the
     *        covariance matrix.
     * @param dense A shared pointer to a den matrix of type Matrix
     */
  Block(Range row_range, Range column_range, IndexPair indices, BlockMatrix matrix);

  Block();
  Block(const Block &);
  Block(Block &&) noexcept;
  Block &operator=(const Block &);
  Block &operator=(Block &&) noexcept;
  ~Block();

  /*! Number of rows of this block */
  [[nodiscard]] Index nrows() const { return row_range_.nelem; }
  /*! Number of columns of this block */
  [[nodiscard]] Index ncols() const { return column_range_.nelem; }

  /*! The row range of this block*/
  [[nodiscard]] Range get_row_range() const { return row_range_; }
  /*! The column range of this block*/
  [[nodiscard]] Range get_column_range() const { return column_range_; }

  /*! The row range of this block*/
  Range &get_row_range() { return row_range_; }
  /*! The column range of this block*/
  Range &get_column_range() { return column_range_; }

  void set_matrix(std::shared_ptr<Sparse> sparse);
  void set_matrix(std::shared_ptr<Matrix> dense);

  /*! Return the diagonal as a vector.*/
  [[nodiscard]] Vector diagonal() const { return matrix_.diagonal(); }

  /*! Return the indices of the retrieval quantities correlated by this block as std::pair. */
  [[nodiscard]] IndexPair get_indices() const { return indices_; }

  /*! Return the indices of the retrieval quantities correlated by this block as std::pair. */
  void set_indices(Index f, Index s) { indices_ = {f, s}; }

  [[nodiscard]] bool not_null() const { return matrix_.not_null(); }
  [[nodiscard]] bool is_dense() const { return matrix_.is_dense(); }
  [[nodiscard]] bool is_sparse() const { return matrix_.is_sparse(); }

  [[nodiscard]] const Matrix &get_dense() const { return matrix_.dense(); }
  Matrix                     &get_dense() { return matrix_.dense(); }

  [[nodiscard]] const Sparse &get_sparse() const { return matrix_.sparse(); }
  Sparse                     &get_sparse() { return matrix_.sparse(); }

  Range     row_range_, column_range_;
  IndexPair indices_;

  BlockMatrix matrix_;
};

/** Adds A B to C, with B a block of a symmetric matrix of the size of the columns of A
 *
 * A block off the diagonal adds its implicit transposed block as well.
 *
 * @param[inout] C May not point at the same data as A
 * @param A Any matrix
 * @param B Any block
 */
void mult_add(StridedMatrixView C, StridedConstMatrixView A, const Block &B);

/** Adds A B to C, with A a block of a symmetric matrix of the size of the rows of B
 *
 * A block off the diagonal adds its implicit transposed block as well.
 *
 * @param[inout] C May not point at the same data as B
 * @param A Any block
 * @param B Any matrix
 */
void mult_add(StridedMatrixView C, const Block &A, StridedConstMatrixView B);

/** Adds A v to w, with A a block of a symmetric matrix of the size of v
 *
 * A block off the diagonal adds its implicit transposed block as well.
 *
 * @param[inout] w May not point at the same data as v
 * @param A Any block
 * @param v Any vector
 */
void mult_add(StridedVectorView w, const Block &A, StridedConstVectorView v);

StridedMatrixView operator+=(StridedMatrixView, const Block &);
void              add_inv(StridedMatrixView A, const Block &);

//------------------------------------------------------------------------------
// Covariance Matrices
//------------------------------------------------------------------------------
/*! A Covariance Matrix
 *
 * This class represents correlations between retrieval quantities in the form
 * of a covariance matrix. The covariance matrix is represented by a vector of
 * blocks that describe the correlations between the retrieval quantities.
 *
 * A block in a covariance matrix is identified by its block-row and
 * block-column indices. The block-row i is defined by the row of blocks that
 * contains the ith diagonal block. Similarly, the block-column j is defined
 * as  the column of block  that contains the jth diagonal block.
 *
 * The covariance matrix class implements overloads for the common
 * ARTS operations for multiplication by matrices and vectors as well as
 * adding covariance matrices to other matrices.
 *
 * Computing inverses of covariance matrices is handled indirectly by providing
 * mult_inv methods that multiply the inverse of the covariance matrix by a given
 * vector or matrix. This, however, requires previously having computed the inverse
 * of the matrix using the compute_inverse method.
 */
class CovarianceMatrix {
 public:
  CovarianceMatrix();

  //! A covariance matrix of the single diagonal block matrix, which must be square
  explicit CovarianceMatrix(BlockMatrix matrix);

  CovarianceMatrix(const CovarianceMatrix &);
  CovarianceMatrix(CovarianceMatrix &&) noexcept;
  CovarianceMatrix &operator=(const CovarianceMatrix &);
  CovarianceMatrix &operator=(CovarianceMatrix &&) noexcept;
  ~CovarianceMatrix();

  // Detached read-only snapshot. Source edits are allowed between preparations,
  // but must not race with preparation. Published snapshots support concurrent reads.
  std::shared_ptr<const CovarianceMatrix> prepared(bool need_precision = false) const;

  explicit operator Matrix() const;
  Matrix   get_inverse() const;

  Index nrows() const;
  Index ncols() const;

  /**! The number of diagonal blocks in the matrix excluding inverses.*/
  Index ndiagblocks() const;

  /**! The number of inverse diagonal blocks in the matrix.*/
  Index ninvdiagblocks() const;

  /**! The number of blocks in the matrix excluding inverses.*/
  Index nblocks() const;

  /**
     * Check if the block with indices (i, j) is contained in the
     * covariance matrix.
     *
     * @param i the block-row index
     * @param j the block-column index
     */
  bool has_block(Index i, Index j);

  /**
     * Return a pointer to the block with indices (i,j). If any
     * of i or j is less than zero, than the first block found in this
     * row or column is returned. This is useful for obtaining the element range
     * corresponding to a given block row or column range.
     *
     * @param i The block-row index of the block to return or -1.
     * @param j The block-column index of the block to return or -1.
     *
     * @return A pointer to the block at (i,j) or nullptr if
     *         this block doesn't exist.
     */
  const Block *get_block(Index i = -1, Index j = -1);

  /** Block in the covariance matrix.
     *
     * @return Reference to the std::vector holding the block
     * objects of this covariance matrix.
     */
  std::vector<Block> &get_blocks() {
    inverses_.clear();
    return correlations_;
  };
  const std::vector<Block> &get_blocks() const { return correlations_; };

  /** Replace covariance blocks, invalidating all stored inverses. */
  void set_blocks(std::vector<Block> blocks);

  /** Check storage, finite values, symmetry, positive definiteness, and any
   * stored inverse. This does not change the covariance or compute its inverse.
   * The optional expected size is checked against full diagonal coverage.
   * Symmetry and inverse consistency use dimensionless relative tolerances.
   */
  void validate(Index   expected_size      = -1,
                Numeric relative_tolerance = 1e-10,
                Index   max_dense_elements = 10000000) const;

  /** Blocks of the inverse covariance matrix.
     *
     * @return Reference to the std::vector holding the blocks
     * objects of the inverse of the covariance matrix.
     */
  std::vector<Block>       &get_inverse_blocks() { return inverses_; };
  const std::vector<Block> &get_inverse_blocks() const { return inverses_; };

  /**
     * Checks that the covariance matrix contains one diagonal block per retrieval
     * quantity.
     *
     * TODO: This should be moved to m_retrieval
     *
     * @param jis The ArrayOfArrayOfIndex containing the first and last indices
     *        of each retrieval quantity in the state vector.
     * @return true if the covariance matrix contains a diagonal block for each
     *         retrieval quantity
     */
  bool has_diagonal_blocks(const ArrayOfArrayOfIndex &jis) const;

  /**
     * Checks that the dimensions of the blocks in the covariance matrix are
     * consistent with ranges occupied by the different retrieval quantities
     * in the state vector.
     *
     * TODO: This should be moved to m_retrieval
     *
     * @param jis The ArrayOfArrayOfIndex containing the first and last indices
     *        of each retrieval quantity in the state vector.
     * @return true if the covariance matrix contains a diagonal block for each
     *         retrieval quantity
     */
  bool is_consistent(const ArrayOfArrayOfIndex &jis) const;

  /**
     * This method checks whether a block is consistent with existing blocks
     * in the covariance matrix, i.e. that there is no other block in the
     * given row i (colum j) that has a different number of rows (columns)
     * than the given block.
     *
     * @param block The block for which to check consistent
     * @return true if the block is consistent with the other block
     *         contained in the matrix
     */
  bool is_consistent(const Block &block) const;

  /**
     * Explicitly materialize inverse blocks. Ordinary mult_inv and solve calls
     * instead prepare diagonal/component factors lazily. Explicit precision
     * consumers (get_inverse, add_inv, inverse_diagonal) request inverses as needed.
     */
  void compute_inverse() const;

  /** Release prepared factors/snapshots and inverse blocks; retain covariance values. */
  void clear_cache();

  /** Add block to covariance matrix.
     *
     * This function add a given block to the covariance matrix.
     * If this block is not consistent with other blocks in the matrix
     * an error will be thrown.
     *
     * @param c The block to add to the covariance matrix
     */
  void add_correlation(Block c);

  /** Add block inverse to covariance matrix.
     *
     * This function adds the inverse of a given block to a covariance
     * matrix. An error will be thrown if the corresponding non-inverse
     * block is not already in the covariance matrix.
     *
     * @param c The inverse of a block already in the matrix.
     */
  void add_correlation_inverse(Block c);

  /** Diagonal elements as vector
     *
     * Extracts the diagonal elements from the covariance matrix.
     * matrix.
     *
     * @return A vector containing the diagonal elements.
     */
  Vector diagonal() const;

  // Exact structure inspection for preparation, without materializing a matrix.
  std::optional<Vector> diagonal_if_diagonal() const;

  /** Diagonal of the inverse of the covariance matrix as vector
     *
     * Extracts the diagonal elements from the inverse of the covariance matrix.
     * This can trigger the computation of the inverse of the matrix, if it has
     * not been provided by the user.
     *
     * @return A vector containing the diagonal elements.
     */
  Vector inverse_diagonal() const;

  // Friend declarations.
  friend void mult(StridedMatrixView, StridedConstMatrixView, const CovarianceMatrix &);
  friend void mult(StridedMatrixView, const CovarianceMatrix &, StridedConstMatrixView);
  friend void mult(StridedVectorView, const CovarianceMatrix &, StridedConstVectorView);

  friend void mult_inv(StridedMatrixView, StridedConstMatrixView, const CovarianceMatrix &);
  friend void mult_inv(StridedMatrixView, const CovarianceMatrix &, StridedConstMatrixView);
  friend void solve(StridedVectorView, const CovarianceMatrix &, StridedConstVectorView);

  friend StridedMatrixView operator+=(StridedMatrixView, const CovarianceMatrix &);
  friend void              add_inv(StridedMatrixView, const CovarianceMatrix &);

  friend std::ostream &operator<<(std::ostream &os, const CovarianceMatrix &v);

 private:
  friend class CovarianceSquareRoot;
  // Immutable factors; acquisition/publication on mutable sources is guarded
  // by preparation_'s mutex. Prepared snapshots need no locking for solves.
  mutable std::shared_ptr<const CovarianceSolveCache> solve_cache_;
  std::shared_ptr<CovariancePreparation>              preparation_;
  bool                                                finalized_ = false;
  bool                                                solve_components(StridedMatrixView, StridedConstMatrixView) const;
  void validate_unlocked(Index expected_size, Numeric relative_tolerance, Index max_dense_elements) const;
  void generate_blocks(std::vector<std::vector<const Block *>> &) const;
  void invert_correlation_block(std::vector<Block> &inverses, std::vector<const Block *> &blocks) const;
  bool has_inverse(IndexPair indices) const;

  std::vector<Block>         correlations_;
  mutable std::vector<Block> inverses_;
};

void mult(StridedMatrixView, StridedConstMatrixView, const CovarianceMatrix &);
void mult(StridedMatrixView, const CovarianceMatrix &, StridedConstMatrixView);
void mult(StridedVectorView, const CovarianceMatrix &, StridedConstVectorView);

void mult_inv(StridedMatrixView, StridedConstMatrixView, const CovarianceMatrix &);
void mult_inv(StridedMatrixView, const CovarianceMatrix &, StridedConstMatrixView);
void solve(StridedVectorView, const CovarianceMatrix &, StridedConstVectorView);

/** Detached component factors S = L L^T for preparatory coordinate transforms.
 * Diagonal components stay diagonal; connected components use Cholesky.
 * The source, including supplied inverse blocks, is validated but not modified.
 */
class CovarianceSquareRoot {
 public:
  explicit CovarianceSquareRoot(const CovarianceMatrix &covariance);
  void multiply_left(StridedMatrixView out, StridedConstMatrixView rhs, bool transpose = false) const;
  void solve_left(StridedMatrixView out, StridedConstMatrixView rhs, bool transpose = false) const;

 private:
  std::shared_ptr<const CovarianceSolveCache> factors_;
  void apply(StridedMatrixView out, StridedConstMatrixView rhs, bool inverse, bool transpose) const;
};

StridedMatrixView operator+=(StridedMatrixView, const CovarianceMatrix &);
void              add_inv(StridedMatrixView, const CovarianceMatrix &);

template <> struct std::formatter<BlockMatrix> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext> FmtContext::iterator format(const BlockMatrix &v, FmtContext &ctx) const {
    if (v.not_null()) { return v.is_dense() ? tags.format(ctx, v.dense()) : tags.format(ctx, v.sparse()); }

    tags.add_if_bracket(ctx, "[]"sv);
    return ctx.out();
  }
};

template <> struct std::formatter<CovarianceMatrix> {
  format_tags tags;

  [[nodiscard]] constexpr auto &inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto &inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context &ctx) {
    std::format_parse_context::iterator v = parse_format_tags(tags, ctx);
    tags.newline                          = not tags.newline;
    return v;
  }

  template <class FmtContext> FmtContext::iterator format(const CovarianceMatrix &v, FmtContext &ctx) const {
    const std::string_view sep = tags.sep();
    tags.add_if_bracket(ctx, "["sv);
    tags.format(ctx, Matrix{v}, sep, v.get_inverse());
    tags.add_if_bracket(ctx, "]"sv);
    return ctx.out();
  }
};

template <> struct xml_io_stream<BlockMatrix> {
  static constexpr std::string_view type_name = "BlockMatrix"sv;

  static void write(std::ostream &os, const BlockMatrix &x, bofstream *pbofs = nullptr, std::string_view name = ""sv);

  static void read(std::istream &is, BlockMatrix &x, bifstream *pbifs = nullptr);
};

template <> struct xml_io_stream<Block> {
  static constexpr std::string_view type_name = "Block"sv;

  static void write(std::ostream &os, const Block &x, bofstream *pbofs = nullptr, std::string_view name = ""sv);

  static void read(std::istream &is, Block &x, bifstream *pbifs = nullptr);
};

template <> struct xml_io_stream<CovarianceMatrix> {
  static constexpr std::string_view type_name = "CovarianceMatrix"sv;

  static void write(std::ostream           &os,
                    const CovarianceMatrix &x,
                    bofstream              *pbofs = nullptr,
                    std::string_view        name  = ""sv);

  static void read(std::istream &is, CovarianceMatrix &x, bifstream *pbifs = nullptr);
};

#endif  // covariance_matrix_h
