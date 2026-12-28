#include "storm-config.h"
#include "test/storm_gtest.h"

#include <algorithm>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "storm-parsers/api/model_descriptions.h"
#include "storm-parsers/api/properties.h"
#include "storm-parsers/parser/PrismParser.h"
#include "storm/adapters/JsonAdapter.h"
#include "storm/api/storm.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/builder/ExplicitModelBuilder.h"
#include "storm/builder/sparsemodel/SparseModelBuilder.h"
#include "storm/builder/sparsemodel/StateGenerator.h"
#include "storm/exceptions/BaseException.h"
#include "storm/languages/jani/Model.h"
#include "storm/modelchecker/results/ExplicitQualitativeCheckResult.h"
#include "storm/modelchecker/results/QuantitativeCheckResult.h"
#include "storm/models/sparse/Pomdp.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/storage/valuations/Valuations.h"

/// Small models for which some builder, parser, or export of Storm once yielded a wrong result.
/// In contrast to the comparisons of the builders in SparseModelBuilderTest.cpp, the expected models are given explicitly.
namespace {

using Model = storm::models::sparse::Model<double>;

/// Maps the values of the given variables in each state to the outgoing choices of that state, e.g. "x=0" -> {"0.5: x=0, 0.5: x=1"}.
/// For CTMCs, the numbers are rates.
using Transitions = std::map<std::string, std::vector<std::string>>;

Transitions getTransitions(Model const& model, std::set<std::string> const& variableNames) {
    auto const& valuations = model.getStateValuations();
    std::set<storm::expressions::Variable> variables;
    for (auto const& name : variableNames) {
        variables.insert(valuations.getManager().getVariable(name));
    }
    std::vector<std::string> states;
    for (uint64_t s = 0; s < model.getNumberOfStates(); ++s) {
        states.push_back(valuations.toString(s, true, variables));
        std::erase(states.back(), '[');
        std::erase(states.back(), ']');
        std::erase(states.back(), '\t');
    }
    Transitions result;
    auto const& matrix = model.getTransitionMatrix();
    for (uint64_t s = 0; s < model.getNumberOfStates(); ++s) {
        std::vector<std::string> choices;
        for (uint64_t row = matrix.getRowGroupIndices()[s]; row < matrix.getRowGroupIndices()[s + 1]; ++row) {
            std::vector<std::string> targets;
            for (auto const& entry : matrix.getRow(row)) {
                std::stringstream target;
                target << entry.getValue() << ": " << states[entry.getColumn()];
                targets.push_back(target.str());
            }
            std::sort(targets.begin(), targets.end());
            choices.emplace_back();
            for (auto const& target : targets) {
                choices.back() += (choices.back().empty() ? "" : ", ") + target;
            }
        }
        std::sort(choices.begin(), choices.end());
        EXPECT_TRUE(result.emplace(states[s], choices).second) << "Multiple states with values " << states[s];
    }
    return result;
}

std::set<std::string> getStates(Model const& model, std::set<std::string> const& variableNames) {
    std::set<std::string> result;
    for (auto const& [state, choices] : getTransitions(model, variableNames)) {
        result.insert(state);
    }
    return result;
}

storm::builder::BuilderOptions fullOptions() {
    storm::builder::BuilderOptions options(true, true);
    options.setBuildStateValuations(true);
    return options;
}

/// Builds the model in the default mode and with exact arithmetic
template<typename ModelType>
std::vector<std::shared_ptr<Model>> build(ModelType const& model, storm::builder::BuilderOptions const& options = fullOptions(), bool withExact = true) {
    std::vector<std::shared_ptr<Model>> result;
    for (bool exact : {false, true}) {
        if (!exact || withExact) {
            storm::builder::SparseModelBuilderSettings settings;
            settings.exactArithmetic = exact;
            result.push_back(storm::builder::SparseModelBuilder<double>(model, options, settings).build());
        }
    }
    return result;
}

/// Builds the model with the legacy builder and adds it to the given models. Does nothing if there is no SMT solver, which the legacy builder always needs.
template<typename ModelType>
void addLegacy([[maybe_unused]] std::vector<std::shared_ptr<Model>>& models, [[maybe_unused]] ModelType const& model,
               [[maybe_unused]] storm::builder::BuilderOptions const& options = fullOptions()) {
#ifdef STORM_HAVE_SMT_SOLVER
    models.push_back(storm::builder::ExplicitModelBuilder<double>(model, storm::generator::NextStateGeneratorOptions(options)).build());
#endif
}

storm::prism::Program parsePrism(std::string const& program) {
    return storm::parser::PrismParser::parseFromString(program, "test").simplify().simplify();
}

/// The parts of a JANI model with a single location l
struct JaniParts {
    std::string type{"dtmc"};
    std::string features{};
    std::string variables{};        // in addition to x
    std::string transientValues{};  // of the location
    std::string edges{};
    std::string further{};  // further entries of the model
    std::string lower{"0"}, upper{"3"}, initial{R"(, "initial-value": 0)"};
    std::string elements{R"({"automaton": "A"})"};
};

std::string toJaniString(JaniParts const& parts) {
    return R"({"jani-version": 1, "name": "test", "type": ")" + parts.type + R"(", "features": [)" + parts.features + R"(], "actions": [], )" + parts.further +
           R"("variables": [{"name": "x", "type": {"kind": "bounded", "base": "int", "lower-bound": )" + parts.lower + R"(, "upper-bound": )" + parts.upper +
           "}" + parts.initial + "}" + (parts.variables.empty() ? "" : ", ") + parts.variables +
           R"(], "automata": [{"name": "A", "locations": [{"name": "l", "transient-values": [)" + parts.transientValues +
           R"(]}], "initial-locations": ["l"], "edges": [)" + parts.edges + R"(]}], "system": {"elements": [)" + parts.elements + R"(]}, "properties": []})";
}

storm::jani::Model parseJani(JaniParts const& parts) {
    return storm::api::parseJaniModelFromString(toJaniString(parts)).first;
}

std::string const selfLoop = R"({"location": "l", "destinations": [{"location": "l"}]})";

/// An edge that assigns the given value to x
std::string edgeTo(std::string const& value, std::string const& guard = "true", std::string const& rate = "") {
    return R"({"location": "l", "guard": {"exp": )" + guard + "}, " + (rate.empty() ? "" : R"("rate": {"exp": )" + rate + "}, ") +
           R"("destinations": [{"location": "l", "assignments": [{"ref": "x", "value": )" + value + "}]}]}";
}

std::string binary(std::string const& op, std::string const& left, std::string const& right) {
    return R"({"op": ")" + op + R"(", "left": )" + left + R"(, "right": )" + right + "}";
}

TEST(ModelSemanticsTest, RepeatedAutomaton) {
    std::string const input = R"({"jani-version": 1, "name": "test", "type": "mdp", "actions": [], "properties": [],
        "automata": [{"name": "A", "locations": [{"name": "l"}], "initial-locations": ["l"],
            "variables": [{"name": "x", "type": {"kind": "bounded", "base": "int", "lower-bound": 0, "upper-bound": 1}, "initial-value": 0}],
            "edges": [{"location": "l", "destinations": [{"location": "l", "assignments": [{"ref": "x", "value": 1}]}]}]}],
        "system": {"elements": [{"automaton": "A"}, {"automaton": "A"}]}})";
    auto const getModel = [&input]() { return storm::api::parseJaniModelFromString(input).first; };
    // The copies of the automaton are created when building the model, which only works once
    auto models = build(getModel(), fullOptions(), false);
    addLegacy(models, getModel());
    for (auto const& model : models) {
        // Each instance has its own variable
        EXPECT_EQ(4ul, model->getNumberOfStates());
        EXPECT_EQ(8ul, model->getNumberOfChoices());
        EXPECT_EQ(8ul, model->getNumberOfTransitions());
    }
}

TEST(ModelSemanticsTest, TransientValuesOfTheCurrentLocation) {
    // Guards, probabilities, and rates refer to the values given by the location. Assignments start with the initial value.
    std::string const variable = R"({"name": "t", "type": "int", "transient": true, "initial-value": 0})";
    std::string const value = R"({"ref": "t", "value": 1})";
    for (auto const& model : build(parseJani({.variables = variable, .transientValues = value, .edges = edgeTo("1", binary("=", R"("t")", "1"))}))) {
        EXPECT_EQ(Transitions({{"x=0", {"1: x=1"}}, {"x=1", {"1: x=1"}}}), getTransitions(*model, {"x"}));
        EXPECT_FALSE(model->getStates("deadlock").get(0) || model->getStates("deadlock").get(1));
    }
    auto const jani = parseJani({.variables = variable, .transientValues = value, .edges = selfLoop});
    storm::builder::sparsemodel::StateGenerator generator(jani, fullOptions());
    auto const isOne = generator.addPredicate(jani.getManager().getVariableExpression("t") == jani.getManager().integer(1));
    generator.enumerateInitialStates([&generator, isOne](uint64_t const* state) { EXPECT_TRUE(generator.satisfies(state, isOne)); });
    for (auto const& model : build(parseJani({.type = "ctmc",
                                              .variables = variable,
                                              .transientValues = value,
                                              .edges = edgeTo("1", binary("=", R"("x")", "0"), binary("+", R"("t")", "1"))}))) {
        EXPECT_EQ(Transitions({{"x=0", {"2: x=1"}}, {"x=1", {"1: x=1"}}}), getTransitions(*model, {"x"}));
    }
    std::string const half = binary("/", R"("t")", "2");
    std::string const probabilisticEdge = R"({"location": "l", "destinations": [
        {"location": "l", "probability": {"exp": )" +
                                          half + R"(}, "assignments": [{"ref": "x", "value": 0}]},
        {"location": "l", "probability": {"exp": )" +
                                          binary("-", "1", half) + R"(}, "assignments": [{"ref": "x", "value": 1}]}]})";
    for (auto const& model : build(parseJani({.variables = variable, .transientValues = value, .edges = probabilisticEdge}))) {
        EXPECT_EQ(Transitions({{"x=0", {"0.5: x=0, 0.5: x=1"}}, {"x=1", {"0.5: x=0, 0.5: x=1"}}}), getTransitions(*model, {"x"}));
    }
    for (auto const& model : build(parseJani({.variables = variable, .transientValues = value, .edges = edgeTo(binary("+", R"("t")", "2"))}))) {
        EXPECT_EQ(std::set<std::string>({"x=0", "x=2"}), getStates(*model, {"x"}));
    }
    // The assigned array element depends on the state: a[x] is one, all other elements are zero
    for (bool isEnabled : {true, false}) {
        auto const array = parseJani({.features = R"("arrays")",
                                      .variables = R"({"name": "a", "transient": true, "type": {"kind": "array", "base": "int"},
                                                       "initial-value": {"op": "ac", "var": "k", "length": 4, "exp": 0}})",
                                      .transientValues = R"({"ref": {"op": "aa", "exp": "a", "index": "x"}, "value": 1})",
                                      .edges = edgeTo("2", binary("=", R"({"op": "aa", "exp": "a", "index": 0})", isEnabled ? "1" : "2"))});
        auto const model = build(array, fullOptions(), false).front();
        EXPECT_EQ(isEnabled ? std::set<std::string>({"x=0", "x=2"}) : std::set<std::string>({"x=0"}), getStates(*model, {"x"}));
    }
}

TEST(ModelSemanticsTest, WeightsAndRates) {
    // Edges of a DTMC are weighted with their rate
    std::string const isInitial = binary("=", R"("x")", "0");
    for (auto const& model : build(parseJani({.edges = edgeTo("1", isInitial, "3") + ", " + edgeTo("2", isInitial)}))) {
        EXPECT_EQ(std::vector<std::string>({"0.25: x=2, 0.75: x=1"}), getTransitions(*model, {"x"}).at("x=0"));
    }
    // The rates of synchronizing edges are multiplied, only one of the two destinations yields a reward
    auto const synchronizing = storm::api::parseJaniModelFromString(R"({"jani-version": 1, "name": "test", "type": "ctmc", "properties": [],
        "actions": [{"name": "a"}], "variables": [{"name": "r", "type": "real", "transient": true, "initial-value": 0}],
        "automata": [{"name": "A", "locations": [{"name": "l"}], "initial-locations": ["l"], "edges": [{"location": "l", "action": "a", "rate": {"exp": 2},
            "destinations": [{"location": "l", "probability": {"exp": 0.5}, "assignments": [{"ref": "r", "value": 1}]},
                             {"location": "l", "probability": {"exp": 0.5}}]}]},
                     {"name": "B", "locations": [{"name": "l"}], "initial-locations": ["l"],
                      "edges": [{"location": "l", "action": "a", "rate": {"exp": 1}, "destinations": [{"location": "l"}]}]}],
        "system": {"elements": [{"automaton": "A"}, {"automaton": "B"}], "syncs": [{"synchronise": ["a", "a"]}]}})")
                                   .first;
    for (auto const& model : build(synchronizing)) {
        ASSERT_EQ(1ul, model->getNumberOfStates());
        EXPECT_EQ(2.0, model->getTransitionMatrix().getRow(0).begin()->getValue());
        EXPECT_EQ(0.5, model->getRewardModel("r").getStateActionReward(0));
    }
    // Rates that are not known when parsing the model
    std::string const function = R"("functions": [{"name": "f", "type": "real", "parameters": [{"name": "p", "type": "int"}],
                                     "body": {"op": "-", "left": "p", "right": 1}}], )";
    auto const functionRate = [&](std::string const& argument) {
        return parseJani({.type = "ctmc",
                          .features = R"("functions")",
                          .edges = edgeTo("1", isInitial, R"({"op": "call", "function": "f", "args": [)" + argument + "]}"),
                          .further = function});
    };
    for (auto const& model : build(functionRate("4"))) {
        EXPECT_EQ(std::vector<std::string>({"3: x=1"}), getTransitions(*model, {"x"}).at("x=0"));
    }
    auto const logarithm = [&isInitial](std::string const& value) {
        return parseJani({.type = "ctmc", .edges = edgeTo("1", isInitial, binary("log", value, "2"))});
    };
    EXPECT_EQ(std::vector<std::string>({"3: x=1"}), getTransitions(*build(logarithm("8"), fullOptions(), false).front(), {"x"}).at("x=0"));
    // Negative rates and probabilities are errors
    STORM_SILENT_EXPECT_THROW(build(functionRate("0")), storm::exceptions::BaseException);
    STORM_SILENT_EXPECT_THROW(build(logarithm("0.5"), fullOptions(), false), storm::exceptions::BaseException);
    STORM_SILENT_EXPECT_THROW(parseJani({.type = "ctmc", .edges = edgeTo("1", isInitial, "-1")}), storm::exceptions::BaseException);
    STORM_SILENT_EXPECT_THROW(build(parsePrism("dtmc\nmodule m\n x : [0..1] init 0;\n [] true -> (x-0.5) : (x'=0) + (1.5-x) : (x'=1);\nendmodule\n")),
                              storm::exceptions::BaseException);
}

TEST(ModelSemanticsTest, Arithmetic) {
    std::string const derived = R"("derived-operators")";
    auto const assigned = [&derived](std::string const& value, bool withExact = true) {
        std::set<std::string> result;
        auto const getModel = [&]() {
            return parseJani(
                {.features = derived, .edges = edgeTo(value, binary("=", R"("x")", "9")), .lower = "-9", .upper = "9", .initial = R"(, "initial-value": 9)"});
        };
        auto models = build(getModel(), fullOptions(), withExact);
        addLegacy(models, getModel());
        for (auto const& model : models) {
            result.merge(getStates(*model, {"x"}));
        }
        result.erase("x=9");
        return result;
    };
    using Values = std::set<std::string>;
    EXPECT_EQ(Values({"x=4"}), assigned(R"({"op": "trc", "exp": 4.2})"));
    EXPECT_EQ(Values({"x=-4"}), assigned(R"({"op": "trc", "exp": -4.2})"));
    EXPECT_EQ(Values({"x=-1"}), assigned(R"({"op": "sgn", "exp": -4.2})"));
    EXPECT_EQ(Values({"x=1"}), assigned(R"({"op": "sgn", "exp": "x"})"));
    // The remainder is never negative, also for negative divisors
    EXPECT_EQ(Values({"x=0"}), assigned(binary("%", "-4", "2")));
    EXPECT_EQ(Values({"x=2"}), assigned(binary("%", "-4", "3")));
    EXPECT_EQ(Values({"x=2"}), assigned(binary("%", "-4", "-3")));
    EXPECT_EQ(Values({"x=0"}), assigned(binary("%", binary("-", "0", R"("x")"), "3")));
    EXPECT_EQ(Values({"x=5"}), assigned(binary("%", binary("-", "0", R"("x")"), "-7")));
    // Transcendental numbers
    std::string const lessThanFour = R"({"op": "ite", "if": )" + binary("<", R"({"constant": "π"})", "4") + R"(, "then": 1, "else": 2})";
    EXPECT_EQ(Values({"x=1"}), assigned(lessThanFour, false));
    // Powers of negative numbers
    std::string const half = binary("*", binary("pow", "-1", "2"), "0.5");
    std::string const edge = R"({"location": "l", "destinations": [{"location": "l", "probability": {"exp": )" + half +
                             R"(}, "assignments": [{"ref": "x", "value": 1}]}, {"location": "l", "probability": {"exp": 0.5}}]})";
    for (auto const& model : build(parseJani({.edges = edge}))) {
        EXPECT_EQ(Transitions({{"x=0", {"0.5: x=0, 0.5: x=1"}}, {"x=1", {"1: x=1"}}}), getTransitions(*model, {"x"}));
    }
}

TEST(ModelSemanticsTest, DivisionByZero) {
    // Erroneous expressions do not matter unless they are evaluated
    for (std::string const op : {"/", "%"}) {
        SCOPED_TRACE(op);
        std::string const variable = R"({"name": "r", "type": "real", "transient": true, "initial-value": 0})";
        std::string const assignment = R"("assignments": [{"ref": "r", "value": )" + binary(op, "1", "0") + "}]";
        auto const getModel = [&](std::string const& guard) {
            return parseJani({.variables = variable,
                              .edges = selfLoop + R"(, {"location": "l", "guard": {"exp": )" + binary("=", R"("x")", guard) +
                                       R"(}, "destinations": [{"location": "l", )" + assignment + "}]}"});
        };
        for (auto const& model : build(getModel("1").substituteConstants())) {
            EXPECT_EQ(1ul, model->getNumberOfStates());
        }
        STORM_SILENT_EXPECT_THROW(build(getModel("0").substituteConstants()), storm::exceptions::BaseException);
    }
}

TEST(ModelSemanticsTest, InitialStates) {
    // All values satisfy -1 < x / 2.75
    auto const restricted = parseJani({.edges = selfLoop,
                                       .further = R"("restrict-initial": {"exp": )" + binary("<", "-1", binary("/", R"("x")", "2.75")) + "}, ",
                                       .lower = "-1",
                                       .upper = "1",
                                       .initial = ""});
    for (auto const& model : build(restricted)) {
        EXPECT_EQ(3ul, model->getNumberOfStates());
        EXPECT_EQ(3ul, model->getInitialStates().getNumberOfSetBits());
    }
    // https://github.com/stormchecker/storm/pull/1262
    for (auto const& model : build(parsePrism("dtmc\nmodule m\n x : [-4..4];\n [] true -> true;\nendmodule\ninit mod(x,2)=1 endinit\n"))) {
        EXPECT_EQ(std::set<std::string>({"x=-3", "x=-1", "x=1", "x=3"}), getStates(*model, {"x"}));
    }
    // https://github.com/stormchecker/storm/issues/694
    for (auto const& model : build(parsePrism("dtmc\nmodule m\n x : [0..99];\n y : [0..99];\n [] true -> true;\nendmodule\ninit x>=0 endinit\n"))) {
        EXPECT_EQ(10000ul, model->getInitialStates().getNumberOfSetBits());
    }
    // https://github.com/stormchecker/storm/issues/744: the variable x is never written
    auto const getProgram = [](std::string const& x) {
        return parsePrism("dtmc\nmodule m\n pc : [0..1] init 0;\n x : " + x + ";\n [] x<=11 -> (pc'=1);\n [] x>11 -> (pc'=0);\nendmodule\n");
    };
    for (auto const& model : build(getProgram("[0..10] init 7"))) {
        EXPECT_EQ(2ul, model->getNumberOfStates());
    }
    STORM_SILENT_EXPECT_THROW(build(getProgram("[0..10] init 12")), storm::exceptions::BaseException);
    STORM_SILENT_EXPECT_THROW(build(getProgram("[0..10] init -1")), storm::exceptions::BaseException);
    for (std::string const initial : {"-1", "3", "4", R"("N")"}) {
        auto const jani = parseJani(
            {.edges = selfLoop, .further = R"("constants": [{"name": "N", "type": "int", "value": 4}], )", .initial = R"(, "initial-value": )" + initial});
        if (initial == "3") {
            EXPECT_EQ(1ul, build(jani).front()->getNumberOfStates());
        } else {
            STORM_SILENT_EXPECT_THROW(build(jani), storm::exceptions::BaseException);
        }
    }
}

TEST(ModelSemanticsTest, RewardsOfDeadlockAndTerminalStates) {
    // https://github.com/stormchecker/storm/pull/1263
    // Deadlock and terminal states keep their state rewards. The added selfloop does not belong to an action and thus yields no action reward.
    for (std::string const type : {"dtmc", "mdp", "ctmc"}) {
        SCOPED_TRACE(type);
        auto const program = storm::parser::PrismParser::parseFromString(type + R"(
module m
  x : [0..2] init 0;
  [a] x<2 -> 1 : (x'=x+1);
endmodule
rewards "time"
  true : x+1;
endrewards
rewards "act"
  [a] true : 1;
endrewards
)",
                                                                         "test", type == "ctmc");
        for (bool terminal : {false, true}) {
            auto options = fullOptions();
            if (terminal) {
                options.addTerminalExpression(program.getManager().getVariableExpression("x") >= program.getManager().integer(1), true);
            }
            for (auto const& model : build(program, options)) {
                uint64_t const numStates = terminal ? 2 : 3;
                ASSERT_EQ(numStates, model->getNumberOfStates());
                auto const& valuations = model->getStateValuations();
                for (uint64_t s = 0; s < numStates; ++s) {
                    int64_t const x = valuations.getInt64Value(s, valuations.getManager().getVariable("x"));
                    EXPECT_EQ(x + 1.0, model->getRewardModel("time").getStateReward(s));
                    EXPECT_EQ(x + 1 == static_cast<int64_t>(numStates) ? 0.0 : 1.0, model->getRewardModel("act").getStateActionReward(s));
                }
            }
        }
    }
    // The same for JANI, where the rewards are given by transient variables
    std::string const variables =
        R"({"name": "time", "type": "real", "transient": true, "initial-value": 0}, {"name": "act", "type": "real", "transient": true, "initial-value": 0})";
    std::string const edge = R"({"location": "l", "guard": {"exp": {"op": "=", "left": "x", "right": 0}}, "destinations": [{"location": "l",
        "assignments": [{"ref": "x", "value": 1}, {"ref": "act", "value": 1}]}]})";
    for (auto const& model : build(parseJani({.type = "mdp", .variables = variables, .transientValues = R"({"ref": "time", "value": 1})", .edges = edge}))) {
        ASSERT_EQ(2ul, model->getNumberOfStates());
        EXPECT_EQ(std::vector<double>({1.0, 1.0}), model->getRewardModel("time").getStateRewardVector());
        uint64_t const deadlock = *model->getStates("deadlock").begin();
        EXPECT_EQ(0.0, model->getRewardModel("act").getStateActionReward(deadlock));
        EXPECT_EQ(1.0, model->getRewardModel("act").getStateActionReward(1 - deadlock));
    }
}

TEST(ModelSemanticsTest, RewardsDoNotDependOnOtherProperties) {
    // https://github.com/stormchecker/storm/issues/1242
    // Property 2 refers to a variable that is not transient. Taking the edge yields the value after the assignment, i.e., 2.
    std::string input = toJaniString({.variables = R"({"name": "t", "type": "real", "transient": true, "initial-value": 0})",
                                      .edges = R"({"location": "l", "destinations": [{"location": "l",
                                                   "assignments": [{"ref": "x", "value": 2}, {"ref": "t", "value": 1}]}]})",
                                      .initial = R"(, "initial-value": 1)"});
    std::string properties;
    for (auto const& [name, reward] :
         std::vector<std::pair<std::string, std::string>>{{"1", R"("t")"}, {"2", R"("x")"}, {"3", R"({"op": "*", "left": 1, "right": "t"})"}}) {
        properties += (properties.empty() ? "" : ", ") + (R"({"name": ")" + name + R"(", "expression": {"op": "filter", "fun": "values",
            "states": {"op": "initial"}, "values": {"op": "Emin", "accumulate": ["steps"], "exp": )" +
                                                          reward + R"(, "reach": {"op": "=", "left": "x", "right": 2}}}})");
    }
    std::string const noProperties = R"("properties": [])";
    input.replace(input.find(noProperties), noProperties.size(), R"("properties": [)" + properties + "]");
    auto const [model, allProperties] = storm::api::parseJaniModelFromString(input);
    std::vector<double> const expected = {1.0, 2.0, 1.0};
    auto const allFormulas = storm::api::extractFormulasFromProperties(allProperties);
    ASSERT_EQ(3ul, allFormulas.size());
    for (auto const& selection : std::vector<std::vector<uint64_t>>{{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 1, 2}}) {
        std::vector<std::shared_ptr<storm::logic::Formula const>> formulas;
        for (auto i : selection) {
            formulas.push_back(allFormulas[i]);
        }
        auto const sparseModel = storm::api::buildSparseModel<double>(model, formulas);
        for (auto i : selection) {
            auto const result = storm::api::verifyWithSparseEngine<double>(sparseModel, storm::api::createTask<double>(allFormulas[i], true));
            result->filter(storm::modelchecker::ExplicitQualitativeCheckResult<double>(sparseModel->getInitialStates()));
            EXPECT_NEAR(expected[i], result->asQuantitativeCheckResult<double>().getMax(), 1e-6) << "Property " << i + 1 << " of " << selection.size();
        }
    }
}

TEST(ModelSemanticsTest, Observations) {
    auto options = fullOptions();
    options.setBuildObservationValuations(true);
    // https://github.com/stormchecker/storm/issues/1202: each observable has its own value
    auto const program = parsePrism(R"(pomdp
observable "a" = s=1;
observable "b" = s=2;
observable "c" = 2*s;
module m
  s : [0..2] init 0;
  [] s=0 -> 0.5 : (s'=1) + 0.5 : (s'=2);
  [] s>0 -> true;
endmodule
)");
    auto models = build(program, options);
    addLegacy(models, program, options);
    for (auto const& model : models) {
        auto const& pomdp = *model->as<storm::models::sparse::Pomdp<double>>();
        ASSERT_EQ(3ul, pomdp.getNumberOfStates());
        auto const& states = pomdp.getStateValuations();
        auto const& observations = pomdp.getObservationValuations();
        for (uint64_t state = 0; state < 3; ++state) {
            auto const s = states.getInt64Value(state, states.getManager().getVariable("s"));
            auto const o = pomdp.getObservation(state);
            EXPECT_EQ(s == 1, observations.getBooleanValue(o, observations.getManager().getVariable("a")));
            EXPECT_EQ(s == 2, observations.getBooleanValue(o, observations.getManager().getVariable("b")));
            EXPECT_EQ(2 * s, observations.getInt64Value(o, observations.getManager().getVariable("c")));
        }
    }
    // https://github.com/stormchecker/storm/issues/1099: the variable is never written, but there is an observable with the same name
    auto const unwritten = parsePrism(R"(pomdp
observables
  x
endobservables
observable "failed" = failed;
module m
  x : [0..2] init 0;
  failed : bool init false;
  [a] x<2 & !failed -> (x'=x+1);
  [a] x=2 | failed -> true;
endmodule
)");
    models = build(unwritten, options);
    addLegacy(models, unwritten, options);
    for (auto const& model : models) {
        auto const& observations = model->as<storm::models::sparse::Pomdp<double>>()->getObservationValuations();
        ASSERT_EQ(3ul, observations.getNumberOfEntities());
        for (uint64_t o = 0; o < 3; ++o) {
            EXPECT_FALSE(observations.getBooleanValue(o, observations.getManager().getVariable("failed")));
        }
    }
}

TEST(ModelSemanticsTest, ExportOfStateValuations) {
    std::string const variables =
        R"({"name": "b", "type": "bool", "initial-value": true}, {"name": "c", "type": "bool", "initial-value": false},
           {"name": "r", "type": "real", "transient": true, "initial-value": 0})";
    // Variables that are never written are not part of the valuations
    std::string const edge =
        R"({"location": "l", "destinations": [{"location": "l", "assignments": [{"ref": "b", "value": "b"}, {"ref": "c", "value": "c"}]}]})";
    for (auto const& model : build(parseJani({.variables = variables, .transientValues = R"({"ref": "r", "value": 0.5})", .edges = edge}))) {
        auto const& valuations = model->getStateValuations();
        auto const b = valuations.getManager().getVariable("b");
        auto const c = valuations.getManager().getVariable("c");
        EXPECT_EQ("[b]", valuations.toString(0, true, std::set<storm::expressions::Variable>{b}));
        EXPECT_EQ("[!c]", valuations.toString(0, true, std::set<storm::expressions::Variable>{c}));
        EXPECT_EQ("[true]", valuations.toString(0, false, std::set<storm::expressions::Variable>{b}));
        // Exact values can be exported, too.
        EXPECT_EQ(0.5, valuations.toJson<double>(0)["r"].get<double>());
        EXPECT_EQ(storm::utility::convertNumber<storm::RationalNumber>(std::string("1/2")),
                  valuations.toJson<storm::RationalNumber>(0)["r"].get<storm::RationalNumber>());
    }
}

}  // namespace
