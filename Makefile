# Compilador e opções
CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra -Iinclude

# Todos os .cpp da pasta src/ e .h da pasta include/
SRC = $(wildcard src/*.cpp)
HDR = $(wildcard include/*.h)

# Nomes dos executáveis
BIN        = main
BIN_STATIC = main_static

# make  ->  compila (linkagem dinâmica)
all: $(BIN)

$(BIN): $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) $(SRC) -o $(BIN)

# make static  ->  compila com linkagem estática (OBS2)
static: $(BIN_STATIC)

$(BIN_STATIC): $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) -static $(SRC) -o $(BIN_STATIC)

# make run  ->  compila (se preciso) e executa
run: $(BIN)
	./$(BIN)

# make testes  ->  executa bateria de casos em massa (sem alterar CSVs)
testes: $(BIN)
	./$(BIN) --testes

# make csv  ->  gera apenas os arquivos CSV na pasta saida/
csv: $(BIN)
	./$(BIN) --csv saida

# make plot  ->  plota os gráficos a partir dos CSVs atuais em saida/ (sem sobrescrever)
plot:
	@if [ -x .venv/bin/python3 ]; then .venv/bin/python3 ferramentas/graficos.py saida; else python3 ferramentas/graficos.py saida; fi

# make graficos  ->  gera os CSVs do sistema padrão e plota os gráficos
graficos: csv plot

# make clean  ->  apaga os executáveis e arquivos gerados em saida/
clean:
	rm -f $(BIN) $(BIN_STATIC) *.o
	@if [ -d saida ]; then find saida -type f ! -name '.gitkeep' -delete; fi

.PHONY: all static run testes csv plot graficos clean
