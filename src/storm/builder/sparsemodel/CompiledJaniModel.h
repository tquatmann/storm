#pragma once

#include "storm/builder/sparsemodel/CompiledModel.h"
#include "storm/languages/jani/Model.h"
#include "storm/languages/jani/eliminator/ArrayEliminator.h"

namespace storm::builder::sparsemodel {

/*!
 * Compiles JANI models.
 */
template<typename Arithmetic>
class CompiledJaniModel : public CompiledModel<Arithmetic> {
   public:
    CompiledJaniModel(storm::jani::Model const& model, storm::builder::BuilderOptions const& options, NumberDomain numberDomain = NumberDomain::Reals);

    storm::expressions::ExpressionManager& getManager() const override;
    std::string const& getActionName(uint64_t actionIndex) const override;
    std::string getLanguageName() const override;
    std::shared_ptr<storm::storage::sparse::ChoiceOrigins> createChoiceOrigins(std::vector<uint64_t>&& identifiers,
                                                                               std::vector<std::vector<uint64_t>> const& identifierToEdges) const override;

    /// Quick check whether the given model is supported (over-approximation).
    static bool canHandle(storm::jani::Model const& model);

   protected:
    std::vector<storm::expressions::Expression> getInitialStateConstraints() const override;

   private:
    void preprocess(storm::jani::Model const& originalModel);
    void createLayoutAndTransientVariables(storm::builder::BuilderOptions const& options);
    /// Determines the transient variables whose values depend on parameters
    void findParametricTransientVariables();
    void createInitialStateInformation();
    void compileAutomata();
    struct ArrayAccess {
        std::string name;
        std::vector<uint64_t> sizes;  // for each dimension
        std::vector<std::optional<storm::expressions::Variable>> elements;
    };
    /// Retrieves the variables that represent the elements of the array that is accessed by the given (full) array access.
    ArrayAccess getArrayAccess(storm::jani::LValue const& lValue) const;
    void compileComposition();
    void compileRewardsLabelsAndTerminals(storm::builder::BuilderOptions const& options);

    std::shared_ptr<storm::jani::Model> model;  // after preprocessing
    storm::jani::ArrayEliminatorData arrayEliminatorData;
    std::vector<std::reference_wrapper<storm::jani::Automaton const>> parallelAutomata;
    std::vector<uint64_t> firstEdgeOfAutomaton;  // index of the first compiled edge
};

}  // namespace storm::builder::sparsemodel
