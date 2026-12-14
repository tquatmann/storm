#include "storm-config.h"
#include "test/storm_gtest.h"

#include "storm-parsers/api/model_descriptions.h"
#include "storm-parsers/api/properties.h"
#include "storm-parsers/parser/PrismParser.h"
#include "storm/api/storm.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/builder/ExplicitModelBuilder.h"
#include "storm/builder/janisparse/JaniSparseModelBuilder.h"
#include "storm/exceptions/BaseException.h"
#include "storm/exceptions/OutOfRangeException.h"
#include "storm/generator/JaniNextStateGenerator.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/languages/jani/Model.h"
#include "storm/modelchecker/results/ExplicitQualitativeCheckResult.h"
#include "storm/modelchecker/results/QuantitativeCheckResult.h"
#include "storm/models/sparse/MarkovAutomaton.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/utility/constants.h"
#include "storm/utility/vector.h"

namespace {

storm::jani::Model getJaniModelFromPrism(std::string const& path, std::string const& constants = "") {
    storm::languages::SymbolicModelDescription description = storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/" + path, true);
    if (!constants.empty()) {
        description = description.preprocess(constants);
    }
    return description.toJani().preprocess().asJaniModel();
}

storm::jani::Model getJaniModel(std::string const& path, std::string const& constants = "") {
    auto model = storm::api::parseJaniModel(STORM_TEST_RESOURCES_DIR "/" + path).first;
    if (!constants.empty()) {
        model = model.defineUndefinedConstants(storm::languages::parseConstantDefinitionString(model.getManager(), constants));
    }
    return model;
}

storm::builder::BuilderOptions fullOptions() {
    storm::builder::BuilderOptions options(true, true);  // all reward models and labels
    options.setBuildChoiceLabels(true);
    options.setBuildStateValuations(true);
    return options;
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildNew(storm::jani::Model const& model, storm::builder::BuilderOptions const& options,
                                                                    storm::builder::JaniSparseBuilderSettings const& settings = {}) {
    return storm::builder::JaniSparseModelBuilder<ValueType>(model, options, settings).build();
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildLegacy(storm::jani::Model const& model, storm::builder::BuilderOptions const& options) {
    return storm::builder::ExplicitModelBuilder<ValueType>(std::make_shared<storm::generator::JaniNextStateGenerator<ValueType>>(model, options)).build();
}

/// Order-independent fingerprint of a model: sizes, labels (with cardinalities), and reward sums.
template<typename ValueType>
void expectSimilar(storm::models::sparse::Model<ValueType> const& expected, storm::models::sparse::Model<ValueType> const& actual, std::string const& name) {
    ASSERT_EQ(expected.getType(), actual.getType()) << name;
    EXPECT_EQ(expected.getNumberOfStates(), actual.getNumberOfStates()) << name;
    EXPECT_EQ(expected.getNumberOfChoices(), actual.getNumberOfChoices()) << name;
    EXPECT_EQ(expected.getNumberOfTransitions(), actual.getNumberOfTransitions()) << name;
    for (auto const& label : expected.getStateLabeling().getLabels()) {
        ASSERT_TRUE(actual.getStateLabeling().containsLabel(label)) << name << " label " << label;
        EXPECT_EQ(expected.getStates(label).getNumberOfSetBits(), actual.getStates(label).getNumberOfSetBits()) << name << " label " << label;
    }
    for (auto const& [rewardModelName, rewardModel] : expected.getRewardModels()) {
        ASSERT_TRUE(actual.hasRewardModel(rewardModelName)) << name << " reward model " << rewardModelName;
        auto const& other = actual.getRewardModel(rewardModelName);
        EXPECT_EQ(rewardModel.hasStateRewards(), other.hasStateRewards()) << name;
        EXPECT_EQ(rewardModel.hasStateActionRewards(), other.hasStateActionRewards()) << name;
        if (rewardModel.hasStateActionRewards() && other.hasStateActionRewards()) {
            ValueType sumExpected = storm::utility::vector::sum_if(rewardModel.getStateActionRewardVector(),
                                                                   storm::storage::BitVector(expected.getNumberOfChoices(), true));
            ValueType sumActual =
                storm::utility::vector::sum_if(other.getStateActionRewardVector(), storm::storage::BitVector(actual.getNumberOfChoices(), true));
            EXPECT_NEAR(storm::utility::convertNumber<double>(sumExpected), storm::utility::convertNumber<double>(sumActual), 1e-6) << name;
        }
    }
    // Same row sums (probabilities/rates) as a multiset
    auto rowSums = [](storm::models::sparse::Model<ValueType> const& m) {
        std::vector<double> result;
        for (uint64_t row = 0; row < m.getTransitionMatrix().getRowCount(); ++row) {
            result.push_back(storm::utility::convertNumber<double>(m.getTransitionMatrix().getRowSum(row)));
        }
        std::sort(result.begin(), result.end());
        return result;
    };
    auto a = rowSums(expected), b = rowSums(actual);
    ASSERT_EQ(a.size(), b.size());
    for (uint64_t i = 0; i < a.size(); ++i) {
        EXPECT_NEAR(a[i], b[i], 1e-9) << name;
    }
}

class JaniSparseModelBuilderTest : public ::testing::Test {
   protected:
    void SetUp() override {
#ifndef STORM_HAVE_SMT_SOLVER
        GTEST_SKIP() << "No SMT solver available.";
#endif
    }
};

TEST_F(JaniSparseModelBuilderTest, SameAsLegacyBuilder) {
    std::vector<std::pair<std::string, std::string>> prismModels = {
        {"dtmc/die.pm", ""},          {"dtmc/brp-16-2.pm", ""},        {"dtmc/crowds-5-5.pm", ""},       {"dtmc/leader-3-5.pm", ""},
        {"dtmc/nand-5-2.pm", ""},     {"ctmc/cluster2.sm", ""},        {"ctmc/embedded2.sm", ""},        {"ctmc/polling2.sm", ""},
        {"ctmc/fms2.sm", ""},         {"ctmc/tandem5.sm", ""},         {"mdp/two_dice.nm", ""},          {"mdp/coin2-2.nm", ""},
        {"mdp/csma2-2.nm", ""},       {"mdp/firewire3-0.5.nm", ""},    {"mdp/leader4.nm", ""},           {"mdp/wlan0-2-2.nm", ""},
        {"ma/simple.ma", ""},         {"ma/hybrid_states.ma", ""},     {"ma/stream2.ma", ""},            {"ma/server.ma", ""},
        {"ma/jobscheduler.ma", ""},   {"ma/polling.ma", "N=3,Q=3"}};
    std::vector<std::pair<std::string, std::string>> janiModels = {{"dtmc/die_array.jani", ""},
                                                                   {"dtmc/die_array_nested.jani", ""},
                                                                   {"dtmc/test_trigonometry.jani", "step_size_rad=0.5235987755982988"},
                                                                   {"ma/ftwc.jani", "N=3,TIME_BOUND=1"},
                                                                   {"mdp/enumerate_init.jani", ""},
                                                                   {"mdp/unassigned-variables.jani", ""},
                                                                   {"mdp/tiny_rewards.jani", ""},
                                                                   {"mdp/synchronization_vector_output_action_index.jani", ""},
                                                                   {"mdp/local_transient_variable.jani", ""},
                                                                   {"mdp/levels_receiver_flips.jani", ""},
                                                                   {"mdp/levels_three_levels.jani", ""},
                                                                   {"mdp/levels_write_two_levels.jani", ""},
                                                                   {"mdp/levels_reward_depends_on_passed.jani", ""}};
    // Models are parsed anew for every build, since array elimination adds variables to the (shared) expression manager.
    auto check = [&](std::function<storm::jani::Model()> const& getModel, std::string const& name) {
        auto options = fullOptions();
        auto legacy = buildLegacy<double>(getModel(), options);
        expectSimilar(*legacy, *buildNew<double>(getModel(), options), name);
        storm::builder::JaniSparseBuilderSettings parallel;
        parallel.numberOfThreads = 4;
        expectSimilar(*legacy, *buildNew<double>(getModel(), options, parallel), name + " (4 threads)");
        if (name.find("trigonometry") == std::string::npos) {  // trigonometric functions can not be evaluated exactly
            auto legacyExact = buildLegacy<storm::RationalNumber>(getModel(), options);
            expectSimilar(*legacyExact, *buildNew<storm::RationalNumber>(getModel(), options), name + " (exact)");
        } else {
            STORM_SILENT_EXPECT_THROW(buildNew<storm::RationalNumber>(getModel(), options), storm::exceptions::BaseException);
        }
    };
    for (auto const& [file, constants] : prismModels) {
        SCOPED_TRACE(file);
        check([&]() { return getJaniModelFromPrism(file, constants); }, file);
    }
    for (auto const& [file, constants] : janiModels) {
        SCOPED_TRACE(file);
        check([&]() { return getJaniModel(file, constants); }, file);
    }
}

TEST_F(JaniSparseModelBuilderTest, ParallelCanonicalOrderIsDeterministic) {
    // One model per type. hybrid_states.ma has states with both Markovian and probabilistic choices (fullOptions() does not apply maximal progress).
    for (auto const& [file, constants] : std::vector<std::pair<std::string, std::string>>{
             {"mdp/csma2-2.nm", ""}, {"dtmc/crowds-5-5.pm", ""}, {"ctmc/polling2.sm", ""}, {"ma/hybrid_states.ma", ""}, {"ma/polling.ma", "N=3,Q=3"}}) {
        SCOPED_TRACE(file);
        auto model = getJaniModelFromPrism(file, constants);
        storm::builder::JaniSparseBuilderSettings settings;
        settings.numberOfThreads = 4;
        settings.canonicalStateOrder = true;
        auto options = fullOptions();
        auto first = buildNew<double>(model, options, settings);
        for (auto storage :
             {storm::builder::JaniSparseBuilderSettings::StorageKind::LockFree, storm::builder::JaniSparseBuilderSettings::StorageKind::Sharded}) {
            settings.storage = storage;
            for (uint64_t i = 0; i < 3; ++i) {
                auto other = buildNew<double>(model, options, settings);
                EXPECT_EQ(first->getTransitionMatrix(), other->getTransitionMatrix());
                EXPECT_EQ(first->getStateLabeling(), other->getStateLabeling());
            }
        }
        // The sequential BFS order coincides with the canonical order
        auto sequential = buildNew<double>(model, options);
        EXPECT_EQ(first->getTransitionMatrix(), sequential->getTransitionMatrix());
        EXPECT_EQ(first->getStateLabeling(), sequential->getStateLabeling());
    }
}

TEST_F(JaniSparseModelBuilderTest, TooManyStates) {
    // Exceeding the maximal number of states must raise an error (and must not hang in parallel mode).
    auto model = getJaniModelFromPrism("mdp/csma2-2.nm", "");
    auto options = fullOptions();
    uint64_t const numStates = buildNew<double>(model, options)->getNumberOfStates();
    using Kind = storm::builder::JaniSparseBuilderSettings::StorageKind;
    for (auto [threads, storage] : std::vector<std::pair<uint64_t, Kind>>{{1, Kind::Sequential}, {4, Kind::Sharded}, {4, Kind::LockFree}}) {
        for (bool canonical : {false, true}) {
            storm::builder::JaniSparseBuilderSettings settings;
            settings.numberOfThreads = threads;
            settings.storage = storage;
            settings.canonicalStateOrder = canonical;
            for (uint64_t limit : {uint64_t(1), uint64_t(100), numStates - 1}) {
                settings.maximalNumberOfStates = limit;
                for (uint64_t repetition = 0; repetition < (threads > 1 ? 5 : 1); ++repetition) {
                    STORM_SILENT_EXPECT_THROW(buildNew<double>(model, options, settings), storm::exceptions::OutOfRangeException);
                }
            }
            settings.maximalNumberOfStates = numStates;
            EXPECT_EQ(numStates, buildNew<double>(model, options, settings)->getNumberOfStates());
        }
    }
}

TEST_F(JaniSparseModelBuilderTest, ModelCheckingResults) {
    // Assignment levels: values passed between automata over several levels (see ExplicitJaniModelBuilderTest)
    std::map<std::string, std::map<std::string, double>> expected = {{"levels_det_transient", {{"xb=2", 1.0}}},
                                                                     {"levels_random_transient", {{"agree1", 0.5}, {"mismatch", 0.0}, {"agree2", 0.5}}},
                                                                     {"levels_next_state_read", {{"agree1", 0.5}, {"mismatch", 0.0}}},
                                                                     {"levels_receiver_flips", {{"a1b2", 0.125}, {"a2b3", 0.375}, {"a1b3", 0.0}}},
                                                                     {"levels_three_levels", {{"xc=3", 1.0}}},
                                                                     {"levels_edge_assignment", {{"agree1", 0.5}, {"mismatch", 0.0}}},
                                                                     {"levels_bool_transient", {{"agree1", 0.5}, {"mismatch", 0.0}}}};
    for (auto const& [file, expectedValues] : expected) {
        auto modelAndProperties = storm::api::parseJaniModel(STORM_TEST_RESOURCES_DIR "/mdp/" + file + ".jani");
        auto formulas = storm::api::extractFormulasFromProperties(modelAndProperties.second);
        for (uint64_t threads : {1ull, 3ull}) {
            storm::builder::JaniSparseBuilderSettings settings;
            settings.numberOfThreads = threads;
            auto model = buildNew<double>(modelAndProperties.first, storm::builder::BuilderOptions(formulas, modelAndProperties.first), settings);
            for (uint64_t i = 0; i < formulas.size(); ++i) {
                auto result = storm::api::verifyWithSparseEngine<double>(model, storm::api::createTask<double>(formulas[i], true));
                result->filter(storm::modelchecker::ExplicitQualitativeCheckResult<double>(model->getInitialStates()));
                EXPECT_NEAR(expectedValues.at(modelAndProperties.second[i].getName()), result->asQuantitativeCheckResult<double>().getMax(), 1e-6)
                    << file << " " << modelAndProperties.second[i].getName();
            }
        }
    }
}

/// A small JANI model with a single automaton, one bounded int variable x and an edge with the given assignment for x.
std::string singleAssignmentModel(std::string const& type, int64_t lower, int64_t upper, int64_t init, std::string const& guard, std::string const& value) {
    return R"({"jani-version": 1, "name": "test", "type": ")" + type + R"(", "features": ["derived-operators"], "actions": [],
        "variables": [{"name": "x", "type": {"kind": "bounded", "base": "int", "lower-bound": )" +
           std::to_string(lower) + R"(, "upper-bound": )" + std::to_string(upper) + R"(}, "initial-value": )" + std::to_string(init) + R"(}],
        "automata": [{"name": "A", "locations": [{"name": "l"}], "initial-locations": ["l"],
        "edges": [{"location": "l", "guard": {"exp": )" +
           guard + R"(}, "destinations": [{"location": "l", "assignments": [{"ref": "x", "value": )" + value + R"(}]}]}]}],
        "system": {"elements": [{"automaton": "A"}]}, "properties": []})";
}

std::set<int64_t> reachableValues(storm::models::sparse::Model<double> const& model, storm::jani::Model const& jani) {
    std::set<int64_t> result;
    auto const& x = jani.getManager().getVariable("x");
    for (uint64_t s = 0; s < model.getNumberOfStates(); ++s) {
        if (model.getStateValuations().entityHasVariable(s, x)) {
            result.insert(model.getStateValuations().getInt64Value(s, x));
        }
    }
    return result;
}

TEST_F(JaniSparseModelBuilderTest, JaniArithmeticSemantics) {
    storm::builder::BuilderOptions options;
    options.setBuildStateValuations(true);
    // JANI "%" is the Euclidean remainder (always non-negative): -4 % 2 = 0, -4 % 3 = 2.
    // Note: Storm's Expression::operator% encodes the remainder as ite(a >= 0, a % b, a % b + b) which yields 2 for -4 % 2. The new builder
    // recognizes this pattern and evaluates the Euclidean remainder instead. (Constant subexpressions are folded by Storm before the builder sees them.)
    for (auto const& [divisor, expected] : std::vector<std::pair<int64_t, int64_t>>{{2, 0}, {3, 2}, {4, 0}, {-3, 2}}) {
        auto jani = storm::api::parseJaniModelFromString(
                        singleAssignmentModel("mdp", -10, 10, -4, "true", R"({"op": "%", "left": "x", "right": )" + std::to_string(divisor) + "}"))
                        .first;
        auto model = buildNew<double>(jani, options);
        EXPECT_EQ(std::set<int64_t>({-4, expected}), reachableValues(*model, jani)) << "-4 % " << divisor;
    }
    // JANI "/" is real division: floor(7 / 2) = 3, but 7 / 2 itself is not an integer and must not be assigned to an int variable
    {
        auto jani = storm::api::parseJaniModelFromString(
                        singleAssignmentModel("mdp", 0, 10, 7, "true", R"({"op": "floor", "exp": {"op": "/", "left": "x", "right": 2}})"))
                        .first;
        auto model = buildNew<double>(jani, options);
        EXPECT_EQ(std::set<int64_t>({7, 3, 1, 0}), reachableValues(*model, jani));
        jani = storm::api::parseJaniModelFromString(singleAssignmentModel("mdp", 0, 10, 7, "true", R"({"op": "/", "left": "x", "right": 2})")).first;
        STORM_SILENT_EXPECT_THROW(buildNew<double>(jani, options), storm::exceptions::BaseException);
    }
    // Out of bounds assignments are errors (unless an out-of-bounds state is requested)
    {
        auto jani = storm::api::parseJaniModelFromString(singleAssignmentModel("mdp", 0, 3, 0, "true", R"({"op": "+", "left": "x", "right": 1})")).first;
        STORM_SILENT_EXPECT_THROW(buildNew<double>(jani, options), storm::exceptions::BaseException);
        auto oobOptions = options;
        oobOptions.setAddOutOfBoundsState(true);
        auto model = buildNew<double>(jani, oobOptions);
        EXPECT_EQ(5ul, model->getNumberOfStates());
        EXPECT_TRUE(model->getStateLabeling().containsLabel("out_of_bounds"));
        EXPECT_EQ(1ul, model->getStates("out_of_bounds").getNumberOfSetBits());
    }
    // Integer overflow is detected
    {
        auto jani = storm::api::parseJaniModelFromString(
                        singleAssignmentModel("mdp", 0, 3, 0, "true", R"({"op": "-", "left": {"op": "*", "left": 4611686018427387904, "right": 4}, "right": 4611686018427387904})"))
                        .first;
        STORM_SILENT_EXPECT_THROW(buildNew<double>(jani, options), storm::exceptions::BaseException);
        // ... but exact (pedantic) mode computes with arbitrary precision: 4*2^62 - 2^62 = 3*2^62 is too large for the variable anyway
        STORM_SILENT_EXPECT_THROW(buildNew<storm::RationalNumber>(jani, options), storm::exceptions::BaseException);
    }
}

TEST_F(JaniSparseModelBuilderTest, ExactProbabilities) {
    // Probabilities 1/3 are represented exactly in pedantic mode
    std::string json = R"({"jani-version": 1, "name": "third", "type": "dtmc", "actions": [],
        "variables": [{"name": "x", "type": {"kind": "bounded", "base": "int", "lower-bound": 0, "upper-bound": 2}, "initial-value": 0}],
        "automata": [{"name": "A", "locations": [{"name": "l"}], "initial-locations": ["l"],
        "edges": [{"location": "l", "guard": {"exp": {"op": "=", "left": "x", "right": 0}}, "destinations": [
            {"location": "l", "probability": {"exp": {"op": "/", "left": 1, "right": 3}}, "assignments": [{"ref": "x", "value": 1}]},
            {"location": "l", "probability": {"exp": {"op": "/", "left": 2, "right": 3}}, "assignments": [{"ref": "x", "value": 2}]}]}]}],
        "system": {"elements": [{"automaton": "A"}]}, "properties": []})";
    auto jani = storm::api::parseJaniModelFromString(json).first;
    auto model = buildNew<storm::RationalNumber>(jani, storm::builder::BuilderOptions());
    EXPECT_EQ(3ul, model->getNumberOfStates());
    storm::RationalNumber third = storm::utility::convertNumber<storm::RationalNumber>(std::string("1/3"));
    bool found = false;
    for (auto const& entry : model->getTransitionMatrix().getRow(0)) {
        found |= entry.getValue() == third;
    }
    EXPECT_TRUE(found);
}

}  // namespace
