#pragma once

#include "storm/environment/Environment.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/languages/jani/ModelFeatures.h"

#include "storm/models/sparse/Ctmc.h"
#include "storm/models/sparse/Dtmc.h"
#include "storm/models/sparse/MarkovAutomaton.h"
#include "storm/models/sparse/Mdp.h"
#include "storm/models/sparse/Pomdp.h"
#include "storm/models/sparse/Smg.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/models/sparse/StochasticTwoPlayerGame.h"
#include "storm/storage/sparse/ModelComponents.h"

#include "storm/builder/BuilderType.h"
#include "storm/builder/DdJaniModelBuilder.h"
#include "storm/builder/DdPrismModelBuilder.h"

#include "storm/generator/JaniNextStateGenerator.h"
#include "storm/generator/PrismNextStateGenerator.h"

#include "storm/builder/ExplicitModelBuilder.h"
#include "storm/builder/sparsemodel/SparseModelBuilder.h"
#include "storm/settings/SettingsManager.h"
#include "storm/settings/modules/BuildSettings.h"

#include "storm/exceptions/NotSupportedException.h"
#include "storm/utility/macros.h"

namespace storm {
namespace api {

inline storm::jani::ModelFeatures getSupportedJaniFeatures(storm::builder::BuilderType const& builderType) {
    return storm::builder::getSupportedJaniFeatures(builderType);
}

template<storm::dd::DdType LibraryType, typename ValueType>
std::shared_ptr<storm::models::symbolic::Model<LibraryType, ValueType>> buildSymbolicModel(
    storm::Environment const& env, storm::languages::SymbolicModelDescription const& model,
    std::vector<std::shared_ptr<storm::logic::Formula const>> const& formulas, bool buildFullModel = false, bool applyMaximumProgress = true,
    bool fixDeadlocks = true) {
    if (model.isPrismProgram()) {
        typename storm::builder::DdPrismModelBuilder<LibraryType, ValueType>::Options options;
        options = typename storm::builder::DdPrismModelBuilder<LibraryType, ValueType>::Options(formulas);
        options.fixDeadlocks = fixDeadlocks;
        if (buildFullModel) {
            options.buildAllLabels = true;
            options.buildAllRewardModels = true;
            options.terminalStates.clear();
        }

        storm::builder::DdPrismModelBuilder<LibraryType, ValueType> builder;
        return builder.build(env, model.asPrismProgram(), options);
    } else {
        STORM_LOG_THROW(model.isJaniModel(), storm::exceptions::NotSupportedException, "Building symbolic model from this model description is unsupported.");
        typename storm::builder::DdJaniModelBuilder<LibraryType, ValueType>::Options options(formulas);
        options.fixDeadlocks = fixDeadlocks;

        if (buildFullModel) {
            options.buildAllLabels = true;
            options.buildAllRewardModels = true;
            options.applyMaximumProgressAssumption = false;
            options.terminalStates.clear();
        } else {
            options.applyMaximumProgressAssumption =
                (model.getModelType() == storm::languages::SymbolicModelDescription::ModelType::MA && applyMaximumProgress);
        }

        storm::builder::DdJaniModelBuilder<LibraryType, ValueType> builder;
        return builder.build(env, model.asJaniModel(), options);
    }
}

template<>
inline std::shared_ptr<storm::models::symbolic::Model<storm::dd::DdType::CUDD, storm::RationalNumber>> buildSymbolicModel(
    storm::Environment const&, storm::languages::SymbolicModelDescription const&, std::vector<std::shared_ptr<storm::logic::Formula const>> const&, bool, bool,
    bool) {
    STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "CUDD does not support rational numbers.");
}

template<>
inline std::shared_ptr<storm::models::symbolic::Model<storm::dd::DdType::CUDD, storm::RationalFunction>> buildSymbolicModel(
    storm::Environment const&, storm::languages::SymbolicModelDescription const&, std::vector<std::shared_ptr<storm::logic::Formula const>> const&, bool, bool,
    bool) {
    STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "CUDD does not support rational functions.");
}

/**
 * Initializes a (legacy) explicit model builder; an object/algorithm that is used to build sparse models. See also makeSparseModelBuilder.
 * @tparam ValueType Type of the probabilities in the sparse model
 * @param model SymbolicModelDescription of the model
 * @param options Builder options
 * @param actionMask An object to restrict which actions are expanded in the builder
 * @return A builder
 */
template<typename ValueType>
storm::builder::ExplicitModelBuilder<ValueType> makeExplicitModelBuilder(
    storm::languages::SymbolicModelDescription const& model, storm::builder::BuilderOptions const& options,
    std::shared_ptr<storm::generator::ActionMask<ValueType>> actionMask = nullptr,
    typename storm::builder::ExplicitModelBuilder<ValueType>::Options const& explorationOptions =
        typename storm::builder::ExplicitModelBuilder<ValueType>::Options()) {
    std::shared_ptr<storm::generator::NextStateGenerator<ValueType, uint32_t>> generator;
    if (model.isPrismProgram()) {
        generator = std::make_shared<storm::generator::PrismNextStateGenerator<ValueType, uint32_t>>(model.asPrismProgram(), options, actionMask);
    } else if (model.isJaniModel()) {
        STORM_LOG_THROW(actionMask == nullptr, storm::exceptions::NotSupportedException, "Action masks for JANI are not yet supported.");
        if constexpr (storm::IsIntervalType<ValueType>) {
            STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "Cannot build JANI models with interval value type.");
        } else {
            generator = std::make_shared<storm::generator::JaniNextStateGenerator<ValueType, uint32_t>>(model.asJaniModel(), options);
        }
    } else {
        STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "Cannot build sparse model from this symbolic model description.");
    }
    return storm::builder::ExplicitModelBuilder<ValueType>(generator, explorationOptions);
}

/**
 * Initializes a sparse model builder. In contrast to the (legacy) explicit model builder, action masks are given as functions and also supported for JANI.
 * If available, the global settings determine the number of threads, the arithmetic, and similar options of the builder.
 * @tparam ValueType Type of the probabilities in the sparse model
 * @param model SymbolicModelDescription of the model. The builder shares the ownership of the description.
 * @param options Builder options
 * @param actionMask If given, only those actions are expanded for which this function returns true. Gets the current state and the index of the action.
 * @param explorationOptions The exploration order, the state limit, and whether deadlocks are fixed
 * @param buildStateLookup If true, SparseModelBuilder::exportStateLookup can be used after building the model
 * @return A builder
 */
template<typename ValueType>
storm::builder::SparseModelBuilder<ValueType> makeSparseModelBuilder(
    std::shared_ptr<storm::languages::SymbolicModelDescription const> const& model, storm::builder::BuilderOptions const& options,
    typename storm::builder::SparseModelBuilder<ValueType>::ActionMask const& actionMask = {},
    typename storm::builder::ExplicitModelBuilder<ValueType>::Options const& explorationOptions =
        typename storm::builder::ExplicitModelBuilder<ValueType>::Options(),
    bool buildStateLookup = false) {
    storm::builder::SparseModelBuilderSettings settings;
    if (storm::settings::hasModule<storm::settings::modules::BuildSettings>()) {
        settings = storm::builder::SparseModelBuilderSettings::fromGlobalSettings();
    }
    settings.explorationOrder = explorationOptions.explorationOrder;
    settings.explorationStateLimit = explorationOptions.explorationStateLimit;
    settings.fixDeadlocks = explorationOptions.fixDeadlocks;
    settings.buildStateLookup = buildStateLookup;
    storm::builder::SparseModelBuilder<ValueType> builder(model, options, settings);
    if (actionMask) {
        builder.setActionMask(actionMask);
    }
    return builder;
}

/**
 * Initializes a sparse model builder that owns a copy of the given model description. See above for the parameters.
 */
template<typename ValueType>
storm::builder::SparseModelBuilder<ValueType> makeSparseModelBuilder(
    storm::languages::SymbolicModelDescription const& model, storm::builder::BuilderOptions const& options,
    typename storm::builder::SparseModelBuilder<ValueType>::ActionMask const& actionMask = {},
    typename storm::builder::ExplicitModelBuilder<ValueType>::Options const& explorationOptions =
        typename storm::builder::ExplicitModelBuilder<ValueType>::Options(),
    bool buildStateLookup = false) {
    return makeSparseModelBuilder<ValueType>(std::make_shared<storm::languages::SymbolicModelDescription const>(model), options, actionMask, explorationOptions,
                                             buildStateLookup);
}

/**
 * Builds a sparse model from the given model description. Uses the legacy builder if this is requested in the global settings.
 */
template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildSparseModel(
    storm::languages::SymbolicModelDescription const& model, storm::builder::BuilderOptions const& options,
    typename storm::builder::ExplicitModelBuilder<ValueType>::Options const& explorationOptions =
        typename storm::builder::ExplicitModelBuilder<ValueType>::Options()) {
    if (storm::settings::hasModule<storm::settings::modules::BuildSettings>()) {
        auto const& buildSettings = storm::settings::getModule<storm::settings::modules::BuildSettings>();
        if (buildSettings.isLegacySparseBuilderSet()) {
            STORM_LOG_THROW(!buildSettings.isPedanticSet(), storm::exceptions::NotSupportedException, "The legacy builder does not support the pedantic mode.");
            return makeExplicitModelBuilder<ValueType>(model, options, nullptr, explorationOptions).build();
        }
    }
    // The builder only exists during this call. Hence, it can refer to the given model description instead of (deeply) copying it.
    std::shared_ptr<storm::languages::SymbolicModelDescription const> const modelReference(std::shared_ptr<void>(), &model);
    return makeSparseModelBuilder<ValueType>(modelReference, options, {}, explorationOptions).build();
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> buildSparseModel(storm::languages::SymbolicModelDescription const& model,
                                                                          std::vector<std::shared_ptr<storm::logic::Formula const>> const& formulas) {
    storm::builder::BuilderOptions options(formulas, model);
    return buildSparseModel<ValueType>(model, options);
}

template<typename ValueType, typename RewardModelType = storm::models::sparse::StandardRewardModel<ValueType>>
std::shared_ptr<storm::models::sparse::Model<ValueType, RewardModelType>> buildSparseModel(
    storm::models::ModelType modelType, storm::storage::sparse::ModelComponents<ValueType, RewardModelType>&& components) {
    switch (modelType) {
        case storm::models::ModelType::Dtmc:
            return std::make_shared<storm::models::sparse::Dtmc<ValueType, RewardModelType>>(std::move(components));
        case storm::models::ModelType::Ctmc:
            return std::make_shared<storm::models::sparse::Ctmc<ValueType, RewardModelType>>(std::move(components));
        case storm::models::ModelType::Mdp:
            return std::make_shared<storm::models::sparse::Mdp<ValueType, RewardModelType>>(std::move(components));
        case storm::models::ModelType::MarkovAutomaton:
            return std::make_shared<storm::models::sparse::MarkovAutomaton<ValueType, RewardModelType>>(std::move(components));
        case storm::models::ModelType::Pomdp:
            return std::make_shared<storm::models::sparse::Pomdp<ValueType, RewardModelType>>(std::move(components));
        case storm::models::ModelType::S2pg:
            return std::make_shared<storm::models::sparse::StochasticTwoPlayerGame<ValueType, RewardModelType>>(std::move(components));
        case storm::models::ModelType::Smg:
            return std::make_shared<storm::models::sparse::Smg<ValueType, RewardModelType>>(std::move(components));
    }
}

}  // namespace api
}  // namespace storm
