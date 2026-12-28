#include "storm-config.h"
#include "test/storm_gtest.h"

#include "storm-parsers/parser/PrismParser.h"
#include "storm/environment/Environment.h"
#include "storm/simulator/PrismProgramSimulator.h"

TEST(PrismProgramSimulatorTest, KnuthYaoDieTest) {
#ifndef STORM_HAVE_SMT_SOLVER
    GTEST_SKIP() << "No SMT solver available.";
#endif
    storm::Environment env;
    storm::prism::Program program = storm::parser::PrismParser::parse(STORM_TEST_RESOURCES_DIR "/mdp/die_c1.nm");
    storm::builder::BuilderOptions options;
    options.setBuildAllRewardModels();

    storm::simulator::DiscreteTimePrismProgramSimulator<double> sim(program, options);
    sim.setSeed(42);
    EXPECT_EQ("coin_flips", sim.getRewardNames()[0]);
    auto rew = sim.getLastRewards();
    rew = sim.getLastRewards();
    EXPECT_EQ(1ul, rew.size());
    EXPECT_EQ(0.0, rew[0]);
    auto labels = sim.getCurrentStateLabelling();
    EXPECT_EQ(0ul, labels.size());
    EXPECT_EQ(2ul, sim.getChoices().size());
    sim.step(0);
    rew = sim.getLastRewards();
    EXPECT_EQ(1ul, rew.size());
    EXPECT_EQ(0.0, rew[0]);
    labels = sim.getCurrentStateLabelling();
    EXPECT_EQ(0ul, labels.size());
    EXPECT_EQ(1ul, sim.getChoices().size());
    sim.step(0);
    rew = sim.getLastRewards();
    EXPECT_EQ(1ul, rew.size());
    EXPECT_EQ(1.0, rew[0]);
    labels = sim.getCurrentStateLabelling();
    EXPECT_EQ(0ul, labels.size());
    sim.step(0);
    rew = sim.getLastRewards();
    EXPECT_EQ(1ul, rew.size());
    EXPECT_EQ(1.0, rew[0]);
    labels = sim.getCurrentStateLabelling();
    EXPECT_EQ(2ul, labels.size());
    EXPECT_TRUE(std::count(labels.begin(), labels.end(), "done") == 1);
    EXPECT_TRUE(std::count(labels.begin(), labels.end(), "five") == 1);
    sim.step(0);
    rew = sim.getLastRewards();
    EXPECT_EQ(1ul, rew.size());
    EXPECT_EQ(0.0, rew[0]);
    labels = sim.getCurrentStateLabelling();
    EXPECT_TRUE(std::count(labels.begin(), labels.end(), "done") == 1);
    EXPECT_TRUE(std::count(labels.begin(), labels.end(), "five") == 1);
}

TEST(PrismProgramSimulatorTest, Constants) {
    // Constants and formulas appear in the bounds of variables, commands, labels, and rewards. They are not substituted beforehand.
    std::string const input = R"(mdp
const int N = 2;
formula done = x=N;
module m
  x : [0..N] init 0;
  [a] !done -> 1 : (x'=x+1);
  [] done -> true;
endmodule
rewards "r"
  [a] true : N;
endrewards
label "end" = done;
label "start" = x=N-2;
)";
    storm::builder::BuilderOptions options;
    options.setBuildAllRewardModels();
    auto const program = storm::parser::PrismParser::parseFromString(input, "test");
    storm::simulator::DiscreteTimePrismProgramSimulator<double> sim(program, options);
    using Labels = std::vector<std::string>;
    EXPECT_EQ(Labels({"start"}), sim.getCurrentStateLabelling());
    auto const initialState = sim.getCurrentState();
    sim.step(0);
    EXPECT_EQ(std::vector<double>({2.0}), sim.getLastRewards());
    EXPECT_EQ(Labels(), sim.getCurrentStateLabelling());
    sim.step(0);
    EXPECT_EQ(Labels({"end"}), sim.getCurrentStateLabelling());
    EXPECT_TRUE(sim.isSinkState());
    sim.resetToState(initialState);
    EXPECT_EQ(Labels({"start"}), sim.getCurrentStateLabelling());
}
