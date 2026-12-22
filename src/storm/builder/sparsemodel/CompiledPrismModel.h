#pragma once

#include "storm/builder/sparsemodel/CompiledModel.h"
#include "storm/languages/prism/Program.h"

namespace storm::builder::sparsemodel {

/*!
 * Compiles PRISM programs. Modules are represented as automata with a single location, commands are edges.
 */
template<typename Arithmetic>
class CompiledPrismModel : public CompiledModel<Arithmetic> {
   public:
    CompiledPrismModel(storm::prism::Program const& program, storm::builder::BuilderOptions const& options, NumberDomain numberDomain = NumberDomain::Reals);

    storm::expressions::ExpressionManager& getManager() const override;
    std::string const& getActionName(uint64_t actionIndex) const override;
    std::string getLanguageName() const override;
    std::shared_ptr<storm::storage::sparse::ChoiceOrigins> createChoiceOrigins(std::vector<uint64_t>&& identifiers,
                                                                               std::vector<std::vector<uint64_t>> const& identifierToEdges) const override;

    /// Quick check whether the given program is supported (over-approximation).
    static bool canHandle(storm::prism::Program const& program, NumberDomain numberDomain = NumberDomain::Reals);

   protected:
    std::vector<storm::expressions::Expression> getInitialStateConstraints() const override;

   private:
    void createLayoutAndInitialStates(storm::builder::BuilderOptions const& options);
    void compileModules();
    void compileRewards(storm::builder::BuilderOptions const& options);
    void compileLabelsAndTerminals(storm::builder::BuilderOptions const& options);
    void compileObservations();

    std::shared_ptr<storm::prism::Program const> program;  // constants and formulas are substituted
};

}  // namespace storm::builder::sparsemodel
