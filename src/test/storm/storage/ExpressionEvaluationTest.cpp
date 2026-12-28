#include "storm-config.h"

#include <cmath>

#include "test/storm_gtest.h"

#include <limits>

#include "storm-parsers/parser/PrismParser.h"
#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/builder/ExplicitModelBuilder.h"
#include "storm/exceptions/BaseException.h"
#include "storm/expressions/ExpressionEvaluator.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/generator/PrismNextStateGenerator.h"
#include "storm/io/umb/export/SparseModelToUmb.h"
#include "storm/io/umb/export/UmbExport.h"
#include "storm/languages/umb/UmbModel.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/storage/valuations/ExpressionEvaluation.h"
#include "storm/storage/valuations/ValuationDescriptionBuilder.h"
#include "storm/storage/valuations/ValuationTransformer.h"
#include "storm/storage/valuations/Valuations.h"
#include "storm/storage/valuations/ValuationsStorage.h"

namespace {
using storm::storage::sparse::evaluateExpression;
using storm::storage::sparse::ExpressionArithmetic;
using storm::storage::sparse::ValuationClassDescription;
using storm::storage::sparse::ValuationDescriptionBuilder;
using storm::storage::sparse::ValuationsStorage;
using Integer = ValuationsStorage::Integer;

ValuationClassDescription::Variable variable(std::string const& name, storm::umb::Type type, uint64_t bits, std::optional<int64_t> offset = {}) {
    return {.name = name, .isOptional = std::nullopt, .type = {type, bits}, .lower = {}, .upper = {}, .offset = offset};
}

/// Expects that the expression evaluates to the given values (in both arithmetics) where expected maps an entity to the value.
template<typename F>
void expectInts(ValuationsStorage const& storage, storm::expressions::Expression const& expression, F const& expected) {
    for (ExpressionArithmetic const arithmetic : {ExpressionArithmetic::Default, ExpressionArithmetic::Exact}) {
        auto const result = evaluateExpression(storage, expression, arithmetic);
        ASSERT_TRUE(result.isType<int64_t>()) << expression;
        ASSERT_EQ(storage.size(), result.size());
        for (uint64_t e = 0; e < storage.size(); ++e) {
            EXPECT_EQ(expected(e), result.get<int64_t>()[e]) << expression << " at entity " << e;
        }
    }
}
}  // namespace

TEST(ExpressionEvaluationTest, AllVariableTypes) {
    auto manager = std::make_shared<storm::expressions::ExpressionManager>();
    auto const b = manager->declareBooleanVariable("b");
    auto const s = manager->declareIntegerVariable("s");
    auto const u = manager->declareIntegerVariable("u");
    auto const full = manager->declareIntegerVariable("full");
    auto const d = manager->declareRationalVariable("d");
    auto const r = manager->declareRationalVariable("r");
    ValuationDescriptionBuilder builder(manager);
    builder.addVariable(variable("s", storm::umb::Type::Int, 7, 3));  // signed with offset
    builder.addBooleanVariable(b);
    builder.addVariable(variable("full", storm::umb::Type::Int, 64));  // spans multiple words
    builder.addVariable(variable("u", storm::umb::Type::Uint, 13));
    builder.addDoubleVariable(d);
    builder.addRationalVariable(r, 40);
    ValuationsStorage storage(builder.buildClassDescription(), manager);

    uint64_t const n = 150;
    auto sValue = [](uint64_t e) { return static_cast<int64_t>(e % 128) - 61; };
    auto uValue = [](uint64_t e) { return static_cast<int64_t>((e * 57) % 8192); };
    auto fullValue = [](uint64_t e) {
        return e == 0 ? std::numeric_limits<int64_t>::min() : (e == 1 ? std::numeric_limits<int64_t>::max() : (static_cast<int64_t>(e) - 75) * 123456789012ll);
    };
    auto dValue = [](uint64_t e) { return (static_cast<double>(e) - 50.0) / 8.0; };
    auto rValue = [](uint64_t e) -> storm::RationalNumber {
        return storm::RationalNumber(static_cast<long>(e) - 70) / storm::RationalNumber(static_cast<long>(e % 7 + 1));
    };
    storage.resize(n);
    for (uint64_t e = 0; e < n; ++e) {
        storage.writeValue<bool>(e, b, e % 3 == 0);
        storage.writeValue<int64_t>(e, s, sValue(e));
        storage.writeValue<int64_t>(e, u, uValue(e));
        storage.writeValue<int64_t>(e, full, fullValue(e));
        storage.writeValue<double>(e, d, dValue(e));
        storage.writeValue<storm::RationalNumber>(e, r, rValue(e));
    }

    auto const integer = [&manager](int64_t v) { return manager->integer(v); };
    expectInts(storage, s, sValue);
    expectInts(storage, u, uValue);
    expectInts(storage, full, fullValue);
    expectInts(storage, s + u * integer(2), [&](uint64_t e) { return sValue(e) + 2 * uValue(e); });
    expectInts(storage, storm::expressions::ite(b, s, storm::expressions::maximum(u, integer(100))),
               [&](uint64_t e) { return e % 3 == 0 ? sValue(e) : std::max<int64_t>(uValue(e), 100); });
    expectInts(storage, storm::expressions::floor(d), [&](uint64_t e) { return static_cast<int64_t>(std::floor(dValue(e))); });

    for (auto arithmetic : {ExpressionArithmetic::Default, ExpressionArithmetic::Exact}) {
        auto const result = evaluateExpression(storage, (s > integer(0) && !b) || full == integer(0), arithmetic);
        ASSERT_TRUE(result.isType<bool>());
        ASSERT_EQ(n, result.size());
        for (uint64_t e = 0; e < n; ++e) {
            EXPECT_EQ((sValue(e) > 0 && e % 3 != 0) || fullValue(e) == 0, result.get<bool>().get(e)) << "entity " << e;
        }
    }

    auto const doubles = evaluateExpression(storage, d * s + manager->rational(0.5));
    ASSERT_TRUE(doubles.isType<double>());
    auto const rationals = evaluateExpression(storage, r / (u + integer(1)) + d, ExpressionArithmetic::Exact);
    ASSERT_TRUE(rationals.isType<storm::RationalNumber>());
    for (uint64_t e = 0; e < n; ++e) {
        EXPECT_NEAR(dValue(e) * sValue(e) + 0.5, doubles.get<double>()[e], 1e-12);
        EXPECT_EQ(rValue(e) / storm::RationalNumber(static_cast<long>(uValue(e) + 1)) + storm::utility::convertNumber<storm::RationalNumber>(dValue(e)),
                  rationals.get<storm::RationalNumber>()[e]);
    }

    // Rational variables can not be represented in default arithmetic
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, r), storm::exceptions::BaseException);
    // Overflows are detected in default arithmetic. Exact arithmetic only requires that the final result can be represented
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, full * integer(4) > integer(0)), storm::exceptions::BaseException);
    auto const noOverflow = evaluateExpression(storage, full * integer(4) > integer(0), ExpressionArithmetic::Exact);
    for (uint64_t e = 0; e < n; ++e) {
        EXPECT_EQ(fullValue(e) > 0, noOverflow.get<bool>().get(e));
    }
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, full * integer(4), ExpressionArithmetic::Exact), storm::exceptions::BaseException);
    // Division by zero follows the floating point semantics in default arithmetic and is an error in exact arithmetic.
    auto const quotients = evaluateExpression(storage, d / s);
    auto const comparisons = evaluateExpression(storage, (s - s) / integer(0) < integer(1));
    bool hasZero = false;
    for (uint64_t e = 0; e < n; ++e) {
        hasZero |= sValue(e) == 0;
        EXPECT_EQ(sValue(e) != 0, std::isfinite(quotients.get<double>()[e]));
        EXPECT_FALSE(comparisons.get<bool>().get(e));  // NaN < 1
    }
    EXPECT_TRUE(hasZero);
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, d / s, ExpressionArithmetic::Exact), storm::exceptions::BaseException);

    // Multiple expressions at once
    auto const both = evaluateExpressions(storage, {s, b});
    ASSERT_EQ(2ul, both.size());
    EXPECT_EQ(sValue(17), both[0].get<int64_t>()[17]);
    EXPECT_TRUE(both[1].get<bool>().get(18));
}

TEST(ExpressionEvaluationTest, WideIntegers) {
    auto manager = std::make_shared<storm::expressions::ExpressionManager>();
    auto const w = manager->declareIntegerVariable("w");
    auto const v = manager->declareIntegerVariable("v");
    ValuationDescriptionBuilder builder(manager);
    builder.addVariable(variable("v", storm::umb::Type::Uint, 3));
    builder.addVariable(variable("w", storm::umb::Type::Int, 90));
    ValuationsStorage storage(builder.buildClassDescription(), manager);
    storage.resize(3);
    Integer const large = Integer(1l << 40) * Integer(1l << 40);
    storage.writeValue<Integer>(0, w, large);
    storage.writeValue<Integer>(1, w, Integer(-large));
    storage.writeValue<Integer>(2, w, Integer(-5));
    auto const result = evaluateExpression(storage, w > manager->integer(std::numeric_limits<int64_t>::max()), ExpressionArithmetic::Exact);
    EXPECT_TRUE(result.get<bool>().get(0));
    EXPECT_FALSE(result.get<bool>().get(1));
    EXPECT_FALSE(result.get<bool>().get(2));
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, w > manager->integer(0)), storm::exceptions::BaseException);
    // Expressions that do not refer to the unsupported variable are fine
    EXPECT_EQ(0, evaluateExpression(storage, v).get<int64_t>()[2]);
}

TEST(ExpressionEvaluationTest, OptionalAndUnsupportedVariables) {
    auto manager = std::make_shared<storm::expressions::ExpressionManager>();
    auto const b = manager->declareBooleanVariable("b");
    auto const i = manager->declareIntegerVariable("i");
    auto const s = manager->declareStringVariable("s");
    auto const unknown = manager->declareIntegerVariable("unknown");
    ValuationDescriptionBuilder builder(manager);
    builder.addBooleanVariable(b);
    builder.addIntegerVariable(i, -10, 10, true);
    builder.addStringVariable(s);
    ValuationsStorage storage(builder.buildClassDescription(), manager);
    for (uint64_t e = 0; e < 10; ++e) {
        storage.emplaceBack<true>([&](auto entity, auto const&, auto& value) {
            using T = std::remove_cvref_t<decltype(value)>;
            if constexpr (std::is_same_v<T, bool>) {
                value = entity % 2 == 0;
            } else if constexpr (std::is_same_v<T, std::optional<int64_t>>) {
                if (entity % 2 == 0) {
                    value = static_cast<int64_t>(entity) - 5;
                }
            }
        });
    }
    // i has no value for entities with odd index
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, i), storm::exceptions::BaseException);
    // ... which is fine if the value is not read
    expectInts(storage, storm::expressions::ite(b, i, manager->integer(7)), [](uint64_t e) { return e % 2 == 0 ? static_cast<int64_t>(e) - 5 : 7; });
    auto const conjunction = evaluateExpression(storage, b && i > manager->integer(0));
    for (uint64_t e = 0; e < 10; ++e) {
        EXPECT_EQ(e % 2 == 0 && e > 5, conjunction.get<bool>().get(e));
    }
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, unknown), storm::exceptions::BaseException);
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, s), storm::exceptions::BaseException);
}

TEST(ExpressionEvaluationTest, MultipleClasses) {
    auto manager = std::make_shared<storm::expressions::ExpressionManager>();
    auto const x = manager->declareIntegerVariable("x");
    auto const y = manager->declareIntegerVariable("y");
    std::vector<ValuationClassDescription> classes;
    {
        ValuationDescriptionBuilder builder(manager);
        builder.addIntegerVariable(x, 0, 7);
        classes.push_back(builder.buildClassDescription());
    }
    {
        ValuationDescriptionBuilder builder(manager);
        builder.addIntegerVariable(y, -20000, 20000);
        builder.addIntegerVariable(x, -100, 100);
        classes.push_back(builder.buildClassDescription());
    }
    ValuationsStorage storage(classes, {manager});
    storage.resize(4, 0);
    storage.resize(9, 1);
    auto xValue = [](uint64_t e) { return e < 4 ? static_cast<int64_t>(e) : -static_cast<int64_t>(e); };
    for (uint64_t e = 0; e < 9; ++e) {
        storage.writeValue<int64_t>(e, x, xValue(e));
    }
    expectInts(storage, x * manager->integer(3), [&](uint64_t e) { return 3 * xValue(e); });
    // y is not a variable of the first class
    STORM_SILENT_EXPECT_THROW(evaluateExpression(storage, y), storm::exceptions::BaseException);
}

TEST(ExpressionEvaluationTest, UmbModel) {
#ifndef STORM_HAVE_SMT_SOLVER
    GTEST_SKIP() << "No SMT solver available.";
#endif
    auto const program = storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/mdp/csma2-2.nm");
    storm::generator::NextStateGeneratorOptions options;
    options.setBuildStateValuations();
    auto const model = storm::builder::ExplicitModelBuilder<double>(program, options).build();
    auto const umb = storm::umb::sparseModelToUmb(*model, storm::umb::ExportOptions());

    auto const manager = storm::umb::createExpressionManagerForValuations(umb, storm::umb::EntityKind::States);
    ASSERT_TRUE(manager->hasVariable("s1"));
    ASSERT_TRUE(manager->hasVariable("x1"));
    auto const s1 = manager->getVariable("s1");
    auto const x1 = manager->getVariable("x1");
    auto const result = storm::umb::evaluateExpression(umb, storm::umb::EntityKind::States, s1 + x1 * manager->integer(10));
    ASSERT_TRUE(result.isType<int64_t>());
    ASSERT_EQ(model->getNumberOfStates(), result.size());
    auto const& valuations = model->getStateValuations();
    auto const s1Original = program.getManager().getVariable("s1");
    auto const x1Original = program.getManager().getVariable("x1");
    for (uint64_t state = 0; state < result.size(); ++state) {
        EXPECT_EQ(valuations.getInt64Value(state, s1Original) + 10 * valuations.getInt64Value(state, x1Original), result.get<int64_t>()[state]);
    }
    // There are no valuations for observations
    STORM_SILENT_EXPECT_THROW(storm::umb::evaluateExpression(umb, storm::umb::EntityKind::Observations, s1), storm::exceptions::BaseException);
}
