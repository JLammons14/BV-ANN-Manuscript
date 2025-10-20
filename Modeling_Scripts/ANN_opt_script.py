#!/usr/bin/env python3

import sys
import os
import numpy as np
import pandas as pd
import itertools
import warnings
import tensorflow as tf
from tensorflow.keras import regularizers
from sklearn.metrics import (
    accuracy_score, confusion_matrix, roc_auc_score
)
from tensorflow.keras.callbacks import EarlyStopping
import matplotlib.pyplot as plt
from sklearn.model_selection import GroupShuffleSplit

warnings.filterwarnings('ignore')


print('Number of arguments:', len(sys.argv) - 1, 'arguments.')
print('Argument List:', str(sys.argv))


# Check for the required command-line arguments

if len(sys.argv) < 8:
    print("Error: Not enough command-line arguments provided.")
    print("Usage: script.py drop_arg seed_arg subset_arg nodes_layer1 nodes_layer2 batch_size_arg reg_strength")
    sys.exit(1)


# Command-line arg example

# Argument 1: drop_arg (0 = no dropout, 1 = dropout)
# Argument 2: seed_arg (index for random seed)
# Argument 3: subset_arg (index for data subset)
# Argument 4: nodes_layer1 (number of nodes in the first hidden layer)
# Argument 5: nodes_layer2 (number of nodes in the second hidden layer; use 0 for single-layer models)
# Argument 6: batch_size_arg (index for batch size)
# Argument 7: reg_strength (float: 0.001 or 0.0001)

# Parse command-line arguments
drop_arg = int(sys.argv[1])
seed_arg = int(sys.argv[2])
subset_arg = int(sys.argv[3])
nodes_layer1 = int(sys.argv[4])
nodes_layer2 = int(sys.argv[5])
batch_size_arg = int(sys.argv[6])
reg_strength = float(sys.argv[7])

print(f"Parsed arguments:")
print(f"drop_arg = {drop_arg}")
print(f"seed_arg = {seed_arg}")
print(f"subset_arg = {subset_arg}")
print(f"nodes_layer1 = {nodes_layer1}")
print(f"nodes_layer2 = {nodes_layer2}")
print(f"batch_size_arg = {batch_size_arg}")
print(f"reg_strength = {reg_strength}")


# Set rand seeds

seed_array = [42, 0, 7, 1234, 6]
if seed_arg < 1 or seed_arg > len(seed_array):
    print(f"Invalid seed_arg: {seed_arg}")
    sys.exit(1)
randstate = seed_array[seed_arg - 1]
np.random.seed(randstate)
tf.random.set_seed(randstate)
print(f"Using random seed: {randstate}")


# regularization

if drop_arg == 1:
    reg_type = 'kernel_elasticnet'
    l1 = reg_strength  # L1 regularization strength
    l2 = reg_strength  # L2 regularization strength
    print(f"Regularization type: {reg_type}")
    print(f"L1 kernel: {l1}, L2 kernel: {l2}")
else:
    reg_type = 'none'
    l1 = 0.0
    l2 = 0.0
    print("No regularization applied as dropout is disabled.")


# batch size
batch_sizes = [32, 16]
if batch_size_arg < 0 or batch_size_arg >= len(batch_sizes):
    print(f"Invalid batch_size_arg: {batch_size_arg}")
    sys.exit(1)
batch_size = batch_sizes[batch_size_arg]
print(f"Batch size: {batch_size}")

## Number features
bactN = 60  # This code is redundant, N features is set by uploaded sample
print(f"Using top {bactN} bacterial features.")

## Paths
data_subsets_dir = '/mnt/beegfs/home/jlamm1/ANN_testing/16snn_v2/modeling_write/r_w_race'
output_dir ='/mnt/beegfs/home/jlamm1/ANN_testing/16snn_v2/modeling_write/r_w_race_res'


os.makedirs(output_dir, exist_ok=True)

print(f"Data subsets directory: {data_subsets_dir}")

print(f"Output directory: {output_dir}")


# pull subset files
subset_filenames = sorted([f for f in os.listdir(data_subsets_dir) if f.endswith('.csv')])

# valid subset
if subset_arg < 1 or subset_arg > len(subset_filenames):
    print(f"Invalid subset_arg: {subset_arg}")
    sys.exit(1)

# Load data subset
data_filename = subset_filenames[subset_arg - 1]
data_path = os.path.join(data_subsets_dir, data_filename)
print(f"Loading data subset from: {data_path}")
dfBV = pd.read_csv(data_path)


# preprocessing

if 'Sample' in dfBV.columns:
    dfBV = dfBV.drop(["Sample"], axis=1)
if 'Bvtype' not in dfBV.columns:
    print("Error: 'Bvtype' column not found in the dataset.")
    sys.exit(1)
if 'Unnamed: 0' in dfBV.columns:
    dfBV = dfBV.drop(["Unnamed: 0"], axis = 1)

# filter and encode labels
array = ['preiBV', 'Healthy']
dfBV = dfBV.loc[dfBV['Bvtype'].isin(array)]
dfBV = dfBV.replace("preiBV", 1)
dfBV = dfBV.replace("Healthy", 0)
groups = dfBV['PID']
x_dfBV = dfBV.drop(['Bvtype','PID'], axis=1)
y_dfBV = dfBV['Bvtype']
print(x_dfBV)

y = y_dfBV.to_numpy()
x = x_dfBV.to_numpy()

print(f"Original data shape: x = {x.shape}, y = {y.shape}")

# Use top  features
x_filt = x
print(f"Filtered data shape: x_filt = {x_filt.shape}")


print(x_filt.dtypes if isinstance(x_filt, pd.DataFrame) else x_filt.dtype)
print(y_dfBV.dtypes if isinstance(y_dfBV, pd.DataFrame) else y_dfBV.dtype)


x_filt = x_filt.astype(np.float32)
y = y.astype(np.float32)



# Split data
from sklearn.model_selection import train_test_split
from sklearn.model_selection import GroupShuffleSplit

gss = GroupShuffleSplit(n_splits=1,test_size = 0.2, random_state =randstate )
tr_idx, val_idx = next(gss.split(x_filt, y, groups))
X_train, X_test = x_filt[tr_idx], x_filt[val_idx]
y_train, y_test = y[tr_idx], y[val_idx]
print(X_train)
# Check class distribution in y_test
unique, counts = np.unique(y_test, return_counts=True)
class_distribution = dict(zip(unique, counts))
print(f"y_test class distribution: {class_distribution}")

## Metrics 
def calculate_metrics(y_true, y_pred):
    cm = confusion_matrix(y_true, y_pred)
    if cm.size == 0:
        print("Confusion matrix is empty.")
        tn, fp, fn, tp = 0, 0, 0, 0
    elif cm.size == 1:
        tn, fp, fn, tp = 0, 0, 0, 0
    elif cm.size == 4:
        tn, fp, fn, tp = cm.ravel()
    else:
        tn, fp, fn, tp = 0, 0, 0, 0  # Handle unexpected cases
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0
    return cm, sensitivity, specificity

## Plot loss & acc.
def plot_loss_accuracy(history, filename):
    plt.figure(figsize=(12, 4))

    # Plot loss
    plt.subplot(1, 2, 1)
    plt.plot(history.history['loss'], label='Train Loss')
    plt.plot(history.history['val_loss'], label='Val Loss')
    plt.title('Model Loss')
    plt.xlabel('Epoch')
    plt.ylabel('Loss')
    plt.legend()

    # Plot accuracy
    plt.subplot(1, 2, 2)
    plt.plot(history.history['accuracy'], label='Train Accuracy')
    plt.plot(history.history['val_accuracy'], label='Val Accuracy')
    plt.title('Model Accuracy')
    plt.xlabel('Epoch')
    plt.ylabel('Accuracy')
    plt.legend()

    plt.tight_layout()
    plt.savefig(filename)
    plt.close()
    print(f"Saved loss and accuracy curves to {filename}")

## Building models
def get_models(
    input_shape: int,
    nodes_layer1: int,
    nodes_layer2: int,
    hidden_layer_activation: str = 'relu',
    num_nodes_at_output: int = 1,
    output_layer_activation: str = 'sigmoid',
    dropout: bool = False,
    reg_type: str = 'none',
    l1: float = 0.0,
    l2: float = 0.0
) -> list:
    models = []
    model = tf.keras.Sequential()
    model.add(tf.keras.layers.InputLayer(input_shape=(input_shape)))
    model_name = ''

  ## regs
    regularizer = {}
    if reg_type == 'kernel_elasticnet':
        regularizer['kernel_regularizer'] = regularizers.L1L2(l1=l1, l2=l2)


# layer1
    model.add(tf.keras.layers.Dense(
        nodes_layer1,
        activation=hidden_layer_activation,
        **regularizer
    ))
    model_name += f'dense{nodes_layer1}_'

    #layer2
    if nodes_layer2 > 0:
        model.add(tf.keras.layers.Dense(
            nodes_layer2,
            activation=hidden_layer_activation,
            **regularizer
        ))
        model_name += f'dense{nodes_layer2}_'

    if dropout:
        model.add(tf.keras.layers.Dropout(0.2))
        model_name += 'Dropout_'

    # Output layer
    model.add(tf.keras.layers.Dense(
        num_nodes_at_output,
        activation=output_layer_activation
    ))
    model._name = model_name.rstrip('_')
    models.append(model)
    print(f"Built model: {model.name}")
    return models


# optimization function

def optimize(
    models: list,
    X_train: np.array,
    y_train: np.array,
    X_test: np.array,
    y_test: np.array,
    epochs: int = 500,
    batch_size: int = 32,
    verbose: int = 0
) -> pd.DataFrame:
    results = []

    for model in models:
        try:
            print(f"Training model: {model.name}")
            res = train(
                model=model,
                X_train=X_train,
                y_train=y_train,
                X_test=X_test,
                y_test=y_test,
                epochs=epochs,
                batch_size=batch_size,
                verbose=verbose
            )
            if res:
                results.append(res)
                print(f"Training completed for model {model.name}")
            else:
                print(f"No results returned for model {model.name}")
        except Exception as e:
            print(f"Error training model {model.name}: {str(e)}")

    if results:
        print(f"Total results collected in optimize: {len(results)}")
    else:
        print("No results collected in optimize.")
    return pd.DataFrame(results)

## Training function
def train(
    model: tf.keras.Sequential,
    X_train,
    y_train,
    X_test,
    y_test,
    epochs,
    batch_size,
    verbose
) -> dict:
    model.compile(
        loss=tf.keras.losses.BinaryCrossentropy(),
        optimizer=tf.keras.optimizers.Adam(),
        metrics=['accuracy']
    )

    # Create a unique identifier for this model based on parameters
    model_id = f"{model.name}-subset{subset_arg}-bactN{bactN}-dropout{drop_arg}-seed{randstate}-reg{reg_type}-l1{l1}-l2{l2}-batch{batch_size}"

    # Define paths for saving
    early_stopping = EarlyStopping(monitor='val_loss', patience=50, restore_best_weights=True)
    
    history = model.fit(
        X_train,
        y_train,
        epochs=epochs,
        batch_size=batch_size,
        validation_data=(X_test, y_test),
        verbose=verbose,
        callbacks=[early_stopping]
    )

    # Get accuracies from the training history
    final_train_accuracy = history.history['accuracy'][-1]
    peak_val_accuracy = max(history.history['val_accuracy'])
    final_train_loss = history.history['loss'][-1]

    print(f"Final training accuracy: {final_train_accuracy}")
    print(f"Peak validation accuracy: {peak_val_accuracy}")

    # Check if final accuracies are within 10% of peak accuracies 
    peak_train_accuracy = max(history.history['accuracy'])
    final_val_accuracy = history.history['val_accuracy'][-1]
    final_val_loss = history.history['val_loss'][-1]
    peak_val_loss = max(history.history['val_loss'])
    
    if (final_train_accuracy >= 0.9 * peak_train_accuracy) and \
       (final_val_accuracy >= 0.9 * peak_val_accuracy):
        print(f"Good accuracy")   
    else:
        print(f"Model {model.name} did not meet performance criteria. Curves not saved.")

    # Evaluate the model
    try:
        preds_prob = model.predict(X_test)
        prediction_classes = (preds_prob > 0.5).astype(int).flatten()

        # Check if y_test contains both classes
        if len(np.unique(y_test)) < 2 or len(np.unique(prediction_classes)) < 2:
            print(f"Warning: Only one class present in y_test or predictions for model {model.name}. Metrics may be undefined.")
            auc_value = None
        else:
            auc_value = roc_auc_score(y_test, preds_prob)

        cm, sensitivity, specificity = calculate_metrics(y_test, prediction_classes)

        test_accuracy = accuracy_score(y_test, prediction_classes)

    except Exception as e:
        print(f"Error during evaluation: {str(e)}")
        # Assign default values or None to the metrics
        cm = None
        sensitivity = None
        specificity = None
        auc_value = None
        test_accuracy = None

    # results
    result = {
        'model_name': model.name,
        'final_train_accuracy': final_train_accuracy,
        'peak_val_accuracy': peak_val_accuracy,
        'test_accuracy': test_accuracy,
        'sensitivity': sensitivity,
        'specificity': specificity,
        'final_val_loss': final_val_loss,
        'final_train_loss': final_train_loss,
        'peak_val_loss': peak_val_loss, 
        'auc': auc_value,
        'subset_filename': data_filename,
        'nodes_layer1': nodes_layer1,
        'nodes_layer2': nodes_layer2,
        'dropout': drop_arg,
        'seed': randstate,
        'bactN': bactN,
        'reg_type': reg_type,
        'l1_kernel': l1,
        'l2_kernel': l2,
        'batch_size': batch_size
    }

    print(f"Result for model {model.name}: {result}")
    return result

### Building Models
models = get_models(
    input_shape=x_filt.shape[1],
    nodes_layer1=nodes_layer1,
    nodes_layer2=nodes_layer2,
    dropout=bool(drop_arg),
    reg_type=reg_type,
    l1=l1,
    l2=l2
)

## Run optimzie models
optimization_results = optimize(
    models=models,
    X_train=X_train,
    y_train=y_train,
    X_test=X_test,
    y_test=y_test,
    epochs=500,
    batch_size=batch_size,
    verbose=1 
)

## check results
if optimization_results.empty:
    print("No optimization results to save.")
else:
    print(f"Optimization results obtained with shape: {optimization_results.shape}")
    print(optimization_results.head())

    # Create a unique output filename
    outputstring = f"{output_dir}/ANN_results-{models[0].name}-subset{subset_arg}-bactN{bactN}-dropout{drop_arg}-seed{randstate}-reg{reg_type}-l1{l1}-l2{l2}-batch{batch_size}.csv"

    # Save the results to a CSV file
    try:
        optimization_results.to_csv(outputstring, index=False)
        print(f"Results saved to {outputstring}")
    except Exception as e:
        print(f"Error saving results to CSV: {str(e)}")

