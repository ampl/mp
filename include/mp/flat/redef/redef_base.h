#ifndef REDEF_BASE_H
#define REDEF_BASE_H

#include <string>
#include <utility>

#include "mp/format.h"
#include "mp/flat/context.h"

namespace mp {

/// A base class for specific Item Converters, such as
/// individual constraint converters.
/// @param ModelConverter
template <class ModelConverter>
class BasicItemConverter {
public:
  /// Constructor
  BasicItemConverter(ModelConverter& mc) : mdl_cvt_(mc) { }

  /// Generic check whether the constraint
  /// needs to be converted despite being recommended for
  /// acceptance by ModelAPI.
  /// Example: PowConstExpConstraint(x, ...) with lb(x)<0.
  /// Default: false.
  template <class ItemType>
  bool IfNeedsConversion(const ItemType& , int ) {
    return false;
  }

  /// Generic check whether the constraint
  /// needs to be skipped from conversion,
  /// despite being not accepted by ModelAPI.
  /// Example: CondLinEQ(x == const).
  /// Default: false.
  template <class ItemType>
  bool IfDelayConversion(const ItemType& , int ) {
    return false;
  }

  /// Generic check whether the constraint
  /// is to stay unconverted, also in the final
  /// conversion phase, despite being not accepted by ModelAPI.
  /// Example: complementarity with NL output.
  /// Default: false.
  template <class ItemType>
  bool IfKeepUnconverted(const ItemType& , int ) {
    return false;
  }

  /// Access const ModelConverter
  const ModelConverter& GetMC() const { return mdl_cvt_; }
  /// Access ModelConverter
  ModelConverter& GetMC() { return mdl_cvt_; }

private:
  ModelConverter& mdl_cvt_;
};


/// A functional constraint converter
/// @param Impl: the final converter
/// @param ModelConverter
template <class Impl, class ModelConverter>
class BasicFuncConstrCvt :
    public BasicItemConverter<ModelConverter> {
public:
  /// Base class
  using Base = BasicItemConverter<ModelConverter>;
  /// Constructor
  BasicFuncConstrCvt(ModelConverter& mc) : Base(mc) { }

  /// Generic Convert(), distinguishes context & result variable.
  /// Distinguish positive and negative context because
  /// if only one of these is necessary, significant model reduction
  /// can be achieved in certain cases.
  ///
  /// Responsible for adding presolve links, if any
  /// @param item: the item to be converted
  /// @param i: item index, used to create a presolve link
  ///
  /// @return Context used for redefinition
  ///
  /// The Impl can reimplement this
  template <class ItemType>
  Context Convert(const ItemType& item, int i) {
    auto ctx = item.GetContext();
    assert(!ctx.IsNone());
    auto rv = item.GetResultVar();
    auto bnd00 = item.GetAprioriBounds();
    auto needNeg = ctx.HasNegative() &&
                   GetMC().lb(rv) < bnd00.second;
    auto needPos = ctx.HasPositive() &&
                   GetMC().ub(rv) > bnd00.first;
    if (needNeg && needPos) {
      MPD( ConvertCtxMix(item, i) );
    }
    else if (needNeg) {
      MPD( ConvertCtxNeg(item, i) );
    }
    else if (needPos) {
      MPD( ConvertCtxPos(item, i) );
    }
    // else, forget
    return ctx;        // We assume the implementation just did that
  }

  /// Convert in mixed context.
  /// By default just separate neg & pos,
  /// but implementation might know better.
  template <class ItemType>
  void ConvertCtxMix(const ItemType& item, int i) {
    MPD( ConvertCtxNeg(item, i) );
    MPD( ConvertCtxPos(item, i) );
  }
  /// Convert in negative context
  template <class ItemType>
  void ConvertCtxNeg(const ItemType& item, int ) {
    MP_RAISE( fmt::format(
                "Conversion of '{}' in negative context "
                "not implemented", item.GetTypeName() ) );
  }
  /// Convert in positive context
  template <class ItemType>
  void ConvertCtxPos(const ItemType& item, int ) {
    MP_RAISE( fmt::format(
                "Conversion of '{}' in positive context "
                "not implemented", item.GetTypeName() ) );
  }

  /// Reuse the stored ModelConverter
  using Base::GetMC;
};


/// To be used by descendants of BasicItemConverter
#define GET_CONSTRAINT_VALUE_NODE(con_type) \
  this->GetMC().GetValueNode((con_type*)nullptr)

/// In the ModelConverter: to use a specific item_cvt_type<>
/// Assumes Impl is the final ModelConverter type
/// @note IfNeedsConversion, IfDelayConversion, IfKeepUnconverted
///   are delegated to the item_cvt_type<>.
#define INSTALL_ITEM_CONVERTER(item_cvt_type) \
  item_cvt_type<Impl> item_cvt__ ## item_cvt_type ## _ \
   { *static_cast<Impl*>(this) }; \
  bool IfHasCvt_impl(const typename \
      item_cvt_type<Impl>::ItemType*) { \
    return true; \
  } \
  bool IfNeedsCvt_impl(const typename \
      item_cvt_type<Impl>::ItemType& con, int i) { \
    return item_cvt__ ## item_cvt_type ## _ . \
      IfNeedsConversion(con, i); \
  } \
  bool IfDelayCvt_impl(const typename \
                     item_cvt_type<Impl>::ItemType& con, int i) { \
      return item_cvt__ ## item_cvt_type ## _ . \
      IfDelayConversion(con, i); \
  } \
  bool IfKeepCvt_impl(const typename \
                     item_cvt_type<Impl>::ItemType& con, int i) { \
      return item_cvt__ ## item_cvt_type ## _ . \
      IfKeepUnconverted(con, i); \
  } \
  Context Convert(const typename \
      item_cvt_type<Impl>::ItemType& con, int i) { \
    return item_cvt__ ## item_cvt_type ## _ . Convert(con, i); \
  }


/// Conversion failure helper
class ConstraintConversionFailure {
  const char *key_;
  std::string msg_;          // owned: messages can be formatted
public:
  ConstraintConversionFailure(const char* key, std::string msg) :
    key_(key), msg_(std::move(msg)) { }
  /// Failure type, used to display infos about failures
  const char* key() const { return key_; }
  /// Detailed message, should help improve model
  const char* message() const { return msg_.c_str(); }
};


/// Graceful constraint conversion failure - no warnings
class ConstraintConversionGracefulFailure {
public:
  ConstraintConversionGracefulFailure() { }
};


} // namespace mp

#endif // REDEF_BASE_H
