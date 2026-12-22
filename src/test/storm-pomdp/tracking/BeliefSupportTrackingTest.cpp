#include "storm-config.h"
#include "test/storm_gtest.h"

#include <algorithm>

#include "storm-parsers/api/model_descriptions.h"
#include "storm-parsers/api/properties.h"
#include "storm-parsers/parser/PrismParser.h"
#include "storm-pomdp/analysis/FormulaInformation.h"
#include "storm-pomdp/generator/BeliefSupportTracker.h"
#include "storm/api/storm.h"
#include "storm/builder/ExplicitModelBuilder.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/transformer/MakePOMDPCanonic.h"

// TODO
// These tests depend on the interpretation of action numbers and those may change.
// A more robust test would take the high-level actions and track on those.

TEST(BeliefSupportTracking, Maze) {
#ifndef STORM_HAVE_SMT_SOLVER
    GTEST_SKIP() << "No SMT solver available.";
#endif
    storm::prism::Program program = storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/pomdp/maze2.prism");
    program = program.preprocess("sl=0.4");
    std::shared_ptr<storm::logic::Formula const> formula = storm::api::parsePropertiesForPrismProgram("Pmax=? [F \"goal\" ]", program).front().getRawFormula();
    std::shared_ptr<storm::models::sparse::Pomdp<double>> pomdp =
        storm::api::buildSparseModel<double>(program, {formula})->as<storm::models::sparse::Pomdp<double>>();
    storm::transformer::MakePOMDPCanonic<double> makeCanonic(*pomdp);
    pomdp = makeCanonic.transform();

    storm::generator::BeliefSupportTracker<double> tracker(*pomdp);
    EXPECT_EQ(pomdp->getInitialStates(), tracker.getCurrentBeliefSupport());

    // Find the relevant observations as their numbering is up to the builder.
    // The six states of the corridors are the only ones that have the same observation as five other states.
    std::vector<uint64_t> statesPerObservation(pomdp->getNrObservations(), 0);
    for (uint64_t state = 0; state < pomdp->getNumberOfStates(); ++state) {
        ++statesPerObservation[pomdp->getObservation(state)];
    }
    uint64_t const corridor = std::find(statesPerObservation.begin(), statesPerObservation.end(), 6ul) - statesPerObservation.begin();
    ASSERT_LT(corridor, pomdp->getNrObservations());
    // Going north (action 2) from the northern end of a corridor leads to a state with a unique observation.
    uint64_t northOfCorridor = corridor;
    for (uint64_t state = 0; state < pomdp->getNumberOfStates() && northOfCorridor == corridor; ++state) {
        if (pomdp->getObservation(state) == corridor) {
            for (auto const& successor : pomdp->getTransitionMatrix().getRow(state, 2)) {
                if (pomdp->getObservation(successor.getColumn()) != corridor) {
                    northOfCorridor = pomdp->getObservation(successor.getColumn());
                }
            }
        }
    }
    ASSERT_NE(corridor, northOfCorridor);

    tracker.track(0, corridor);
    auto beliefsup = tracker.getCurrentBeliefSupport();
    EXPECT_EQ(6ul, beliefsup.getNumberOfSetBits());
    tracker.track(0, corridor);
    EXPECT_EQ(beliefsup, tracker.getCurrentBeliefSupport());
    tracker.track(0, northOfCorridor);
    EXPECT_TRUE(tracker.getCurrentBeliefSupport().empty());
    tracker.reset();
    EXPECT_EQ(pomdp->getInitialStates(), tracker.getCurrentBeliefSupport());
    tracker.track(0, corridor);
    EXPECT_EQ(beliefsup, tracker.getCurrentBeliefSupport());
    tracker.track(1, corridor);
    EXPECT_EQ(beliefsup, tracker.getCurrentBeliefSupport());
    tracker.track(2, northOfCorridor);
    EXPECT_EQ(1ul, tracker.getCurrentBeliefSupport().getNumberOfSetBits());
    tracker.track(3, corridor);
    EXPECT_EQ(1ul, tracker.getCurrentBeliefSupport().getNumberOfSetBits());
    tracker.track(3, corridor);
    EXPECT_EQ(2ul, tracker.getCurrentBeliefSupport().getNumberOfSetBits());
}
