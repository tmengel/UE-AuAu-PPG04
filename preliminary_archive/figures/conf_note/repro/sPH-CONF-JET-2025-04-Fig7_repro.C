#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_et_vs_centrality_oversigma()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:30:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,800);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16.09016,0.6,85.69422,1.6);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.05);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_area_basic_div_fx1051[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_area_basic_div_fy1051[9] = { 1.167865, 1.210651, 1.267213, 1.289497, 1.281198, 1.229082, 1.17748, 1.114786, 1.06571 };
   Double_t g_area_basic_div_fex1051[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_area_basic_div_fey1051[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   TGraphErrors *gre = new TGraphErrors(9,g_area_basic_div_fx1051,g_area_basic_div_fy1051,g_area_basic_div_fex1051,g_area_basic_div_fey1051);
   gre->SetName("g_area_basic_div");
   gre->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_area_basic_div1051 = new TH1F("Graph_g_area_basic_div1051","Graph",100,0,82.25);
   Graph_g_area_basic_div1051->SetMinimum(0.75);
   Graph_g_area_basic_div1051->SetMaximum(1.55);
   Graph_g_area_basic_div1051->SetDirectory(nullptr);
   Graph_g_area_basic_div1051->SetStats(0);
   Graph_g_area_basic_div1051->SetLineWidth(2);
   Graph_g_area_basic_div1051->SetMarkerStyle(20);
   Graph_g_area_basic_div1051->SetMarkerSize(1.2);
   Graph_g_area_basic_div1051->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_area_basic_div1051->GetXaxis()->SetRange(0,98);
   Graph_g_area_basic_div1051->GetXaxis()->SetLabelFont(42);
   Graph_g_area_basic_div1051->GetXaxis()->SetLabelSize(0.05);
   Graph_g_area_basic_div1051->GetXaxis()->SetTitleSize(0.05);
   Graph_g_area_basic_div1051->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic_div1051->GetXaxis()->SetTitleFont(42);
   Graph_g_area_basic_div1051->GetYaxis()->SetTitle("#sigma(#delta E_{T}) / #sigma_{P}");
   Graph_g_area_basic_div1051->GetYaxis()->SetLabelFont(42);
   Graph_g_area_basic_div1051->GetYaxis()->SetLabelSize(0.05);
   Graph_g_area_basic_div1051->GetYaxis()->SetTitleSize(0.05);
   Graph_g_area_basic_div1051->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_area_basic_div1051->GetYaxis()->SetTitleFont(42);
   Graph_g_area_basic_div1051->GetZaxis()->SetLabelFont(42);
   Graph_g_area_basic_div1051->GetZaxis()->SetLabelSize(0.05);
   Graph_g_area_basic_div1051->GetZaxis()->SetTitleSize(0.05);
   Graph_g_area_basic_div1051->GetZaxis()->SetTitleOffset(1);
   Graph_g_area_basic_div1051->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_area_basic_div1051);
   
   gre->Draw("ap");
   
   Double_t g_area_rand_div_fx1052[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_area_rand_div_fy1052[9] = { 0.9604262, 0.9558084, 0.9495821, 0.9452822, 0.9470314, 0.947125, 0.9450376, 0.9473349, 0.9618462 };
   Double_t g_area_rand_div_fex1052[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_area_rand_div_fey1052[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_area_rand_div_fx1052,g_area_rand_div_fy1052,g_area_rand_div_fex1052,g_area_rand_div_fey1052);
   gre->SetName("g_area_rand_div");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#ff0000");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#ff0000");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(24);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_area_rand_div1052 = new TH1F("Graph_g_area_rand_div1052","Graph",100,0,82.25);
   Graph_g_area_rand_div1052->SetMinimum(0.9433567);
   Graph_g_area_rand_div1052->SetMaximum(0.9635271);
   Graph_g_area_rand_div1052->SetDirectory(nullptr);
   Graph_g_area_rand_div1052->SetStats(0);
   Graph_g_area_rand_div1052->SetLineWidth(2);
   Graph_g_area_rand_div1052->SetMarkerStyle(20);
   Graph_g_area_rand_div1052->SetMarkerSize(1.2);
   Graph_g_area_rand_div1052->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_area_rand_div1052->GetXaxis()->SetLabelFont(42);
   Graph_g_area_rand_div1052->GetXaxis()->SetLabelSize(0.05);
   Graph_g_area_rand_div1052->GetXaxis()->SetTitleSize(0.05);
   Graph_g_area_rand_div1052->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_area_rand_div1052->GetXaxis()->SetTitleFont(42);
   Graph_g_area_rand_div1052->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_area_rand_div1052->GetYaxis()->SetLabelFont(42);
   Graph_g_area_rand_div1052->GetYaxis()->SetLabelSize(0.05);
   Graph_g_area_rand_div1052->GetYaxis()->SetTitleSize(0.05);
   Graph_g_area_rand_div1052->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_area_rand_div1052->GetYaxis()->SetTitleFont(42);
   Graph_g_area_rand_div1052->GetZaxis()->SetLabelFont(42);
   Graph_g_area_rand_div1052->GetZaxis()->SetLabelSize(0.05);
   Graph_g_area_rand_div1052->GetZaxis()->SetTitleSize(0.05);
   Graph_g_area_rand_div1052->GetZaxis()->SetTitleOffset(1);
   Graph_g_area_rand_div1052->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_area_rand_div1052);
   
   gre->Draw("p");
   
   Double_t g_poission_basic_over_basic_fx1053[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_basic_over_basic_fy1053[9] = { 1, 1, 1, 1, 1, 1, 1, 1, 1 };
   Double_t g_poission_basic_over_basic_fex1053[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_basic_over_basic_fey1053[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_basic_over_basic_fx1053,g_poission_basic_over_basic_fy1053,g_poission_basic_over_basic_fex1053,g_poission_basic_over_basic_fey1053);
   gre->SetName("g_poission_basic_over_basic");
   gre->SetTitle("Graph");
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_basic_over_basic1053 = new TH1F("Graph_g_poission_basic_over_basic1053","Graph",100,0,82.25);
   Graph_g_poission_basic_over_basic1053->SetMinimum(0.9);
   Graph_g_poission_basic_over_basic1053->SetMaximum(2.1);
   Graph_g_poission_basic_over_basic1053->SetDirectory(nullptr);
   Graph_g_poission_basic_over_basic1053->SetStats(0);
   Graph_g_poission_basic_over_basic1053->SetLineWidth(2);
   Graph_g_poission_basic_over_basic1053->SetMarkerStyle(20);
   Graph_g_poission_basic_over_basic1053->SetMarkerSize(1.2);
   Graph_g_poission_basic_over_basic1053->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_basic_over_basic1053->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_basic_over_basic1053->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_basic_over_basic1053->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_basic_over_basic1053->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_basic_over_basic1053->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_basic_over_basic1053->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_basic_over_basic1053->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_basic_over_basic1053->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_basic_over_basic1053->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_basic_over_basic1053->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_basic_over_basic1053->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_basic_over_basic1053->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_basic_over_basic1053->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_basic_over_basic1053->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_basic_over_basic1053->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_basic_over_basic1053->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_basic_over_basic1053);
   
   gre->Draw("l");
   
   Double_t g_poission_v2_over_basic_fx1054[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v2_over_basic_fy1054[9] = { 1.090557, 1.152816, 1.220526, 1.253545, 1.221546, 1.156447, 1.092568, 1.048922, 1.028673 };
   Double_t g_poission_v2_over_basic_fex1054[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v2_over_basic_fey1054[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v2_over_basic_fx1054,g_poission_v2_over_basic_fy1054,g_poission_v2_over_basic_fex1054,g_poission_v2_over_basic_fey1054);
   gre->SetName("g_poission_v2_over_basic");
   gre->SetTitle("Graph");
   gre->SetLineStyle(2);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v2_over_basic1054 = new TH1F("Graph_g_poission_v2_over_basic1054","Graph",100,0,82.25);
   Graph_g_poission_v2_over_basic1054->SetMinimum(1.006185);
   Graph_g_poission_v2_over_basic1054->SetMaximum(1.276032);
   Graph_g_poission_v2_over_basic1054->SetDirectory(nullptr);
   Graph_g_poission_v2_over_basic1054->SetStats(0);
   Graph_g_poission_v2_over_basic1054->SetLineWidth(2);
   Graph_g_poission_v2_over_basic1054->SetMarkerStyle(20);
   Graph_g_poission_v2_over_basic1054->SetMarkerSize(1.2);
   Graph_g_poission_v2_over_basic1054->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v2_over_basic1054->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v2_over_basic1054->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_over_basic1054->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_over_basic1054->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_over_basic1054->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v2_over_basic1054->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v2_over_basic1054->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v2_over_basic1054->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_over_basic1054->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_over_basic1054->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v2_over_basic1054->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v2_over_basic1054->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v2_over_basic1054->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v2_over_basic1054->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v2_over_basic1054->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v2_over_basic1054->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v2_over_basic1054);
   
   gre->Draw("l");
   
   Double_t g_poission_v3_over_basic_fx1055[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_poission_v3_over_basic_fy1055[9] = { 1.118394, 1.182523, 1.247715, 1.274495, 1.236833, 1.166119, 1.097444, 1.050656, 1.029334 };
   Double_t g_poission_v3_over_basic_fex1055[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_poission_v3_over_basic_fey1055[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_poission_v3_over_basic_fx1055,g_poission_v3_over_basic_fy1055,g_poission_v3_over_basic_fex1055,g_poission_v3_over_basic_fey1055);
   gre->SetName("g_poission_v3_over_basic");
   gre->SetTitle("Graph");
   gre->SetLineStyle(10);
   gre->SetLineWidth(3);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_poission_v3_over_basic1055 = new TH1F("Graph_g_poission_v3_over_basic1055","Graph",100,0,82.25);
   Graph_g_poission_v3_over_basic1055->SetMinimum(1.004818);
   Graph_g_poission_v3_over_basic1055->SetMaximum(1.299011);
   Graph_g_poission_v3_over_basic1055->SetDirectory(nullptr);
   Graph_g_poission_v3_over_basic1055->SetStats(0);
   Graph_g_poission_v3_over_basic1055->SetLineWidth(2);
   Graph_g_poission_v3_over_basic1055->SetMarkerStyle(20);
   Graph_g_poission_v3_over_basic1055->SetMarkerSize(1.2);
   Graph_g_poission_v3_over_basic1055->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_poission_v3_over_basic1055->GetXaxis()->SetLabelFont(42);
   Graph_g_poission_v3_over_basic1055->GetXaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_over_basic1055->GetXaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_over_basic1055->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_over_basic1055->GetXaxis()->SetTitleFont(42);
   Graph_g_poission_v3_over_basic1055->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_poission_v3_over_basic1055->GetYaxis()->SetLabelFont(42);
   Graph_g_poission_v3_over_basic1055->GetYaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_over_basic1055->GetYaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_over_basic1055->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_poission_v3_over_basic1055->GetYaxis()->SetTitleFont(42);
   Graph_g_poission_v3_over_basic1055->GetZaxis()->SetLabelFont(42);
   Graph_g_poission_v3_over_basic1055->GetZaxis()->SetLabelSize(0.05);
   Graph_g_poission_v3_over_basic1055->GetZaxis()->SetTitleSize(0.05);
   Graph_g_poission_v3_over_basic1055->GetZaxis()->SetTitleOffset(1);
   Graph_g_poission_v3_over_basic1055->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_poission_v3_over_basic1055);
   
   gre->Draw("l");
   
   Double_t g_mult_basic_div_fx1056[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_mult_basic_div_fy1056[9] = { 1.159023, 1.20425, 1.258383, 1.28487, 1.276457, 1.225447, 1.176698, 1.122396, 1.077508 };
   Double_t g_mult_basic_div_fex1056[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_mult_basic_div_fey1056[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_mult_basic_div_fx1056,g_mult_basic_div_fy1056,g_mult_basic_div_fex1056,g_mult_basic_div_fey1056);
   gre->SetName("g_mult_basic_div");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(21);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_mult_basic_div1056 = new TH1F("Graph_g_mult_basic_div1056","Graph",100,0,82.25);
   Graph_g_mult_basic_div1056->SetMinimum(1.056771);
   Graph_g_mult_basic_div1056->SetMaximum(1.305607);
   Graph_g_mult_basic_div1056->SetDirectory(nullptr);
   Graph_g_mult_basic_div1056->SetStats(0);
   Graph_g_mult_basic_div1056->SetLineWidth(2);
   Graph_g_mult_basic_div1056->SetMarkerStyle(20);
   Graph_g_mult_basic_div1056->SetMarkerSize(1.2);
   Graph_g_mult_basic_div1056->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_mult_basic_div1056->GetXaxis()->SetLabelFont(42);
   Graph_g_mult_basic_div1056->GetXaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic_div1056->GetXaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic_div1056->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic_div1056->GetXaxis()->SetTitleFont(42);
   Graph_g_mult_basic_div1056->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_mult_basic_div1056->GetYaxis()->SetLabelFont(42);
   Graph_g_mult_basic_div1056->GetYaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic_div1056->GetYaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic_div1056->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_mult_basic_div1056->GetYaxis()->SetTitleFont(42);
   Graph_g_mult_basic_div1056->GetZaxis()->SetLabelFont(42);
   Graph_g_mult_basic_div1056->GetZaxis()->SetLabelSize(0.05);
   Graph_g_mult_basic_div1056->GetZaxis()->SetTitleSize(0.05);
   Graph_g_mult_basic_div1056->GetZaxis()->SetTitleOffset(1);
   Graph_g_mult_basic_div1056->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_mult_basic_div1056);
   
   gre->Draw("pe");
   
   Double_t g_mult_rand_div_fx1057[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_mult_rand_div_fy1057[9] = { 0.9993566, 0.9922882, 0.9763746, 0.9627739, 0.9572112, 0.9526768, 0.9478436, 0.9516582, 0.9755691 };
   Double_t g_mult_rand_div_fex1057[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_mult_rand_div_fey1057[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_mult_rand_div_fx1057,g_mult_rand_div_fy1057,g_mult_rand_div_fex1057,g_mult_rand_div_fey1057);
   gre->SetName("g_mult_rand_div");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#3366ff");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#3366ff");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(25);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_mult_rand_div1057 = new TH1F("Graph_g_mult_rand_div1057","Graph",100,0,82.25);
   Graph_g_mult_rand_div1057->SetMinimum(0.9426923);
   Graph_g_mult_rand_div1057->SetMaximum(1.004508);
   Graph_g_mult_rand_div1057->SetDirectory(nullptr);
   Graph_g_mult_rand_div1057->SetStats(0);
   Graph_g_mult_rand_div1057->SetLineWidth(2);
   Graph_g_mult_rand_div1057->SetMarkerStyle(20);
   Graph_g_mult_rand_div1057->SetMarkerSize(1.2);
   Graph_g_mult_rand_div1057->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_mult_rand_div1057->GetXaxis()->SetLabelFont(42);
   Graph_g_mult_rand_div1057->GetXaxis()->SetLabelSize(0.05);
   Graph_g_mult_rand_div1057->GetXaxis()->SetTitleSize(0.05);
   Graph_g_mult_rand_div1057->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_mult_rand_div1057->GetXaxis()->SetTitleFont(42);
   Graph_g_mult_rand_div1057->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_mult_rand_div1057->GetYaxis()->SetLabelFont(42);
   Graph_g_mult_rand_div1057->GetYaxis()->SetLabelSize(0.05);
   Graph_g_mult_rand_div1057->GetYaxis()->SetTitleSize(0.05);
   Graph_g_mult_rand_div1057->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_mult_rand_div1057->GetYaxis()->SetTitleFont(42);
   Graph_g_mult_rand_div1057->GetZaxis()->SetLabelFont(42);
   Graph_g_mult_rand_div1057->GetZaxis()->SetLabelSize(0.05);
   Graph_g_mult_rand_div1057->GetZaxis()->SetTitleSize(0.05);
   Graph_g_mult_rand_div1057->GetZaxis()->SetTitleOffset(1);
   Graph_g_mult_rand_div1057->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_mult_rand_div1057);
   
   gre->Draw("pe");
   
   Double_t g_sub1_basic_div_fx1058[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_sub1_basic_div_fy1058[9] = { 1.110696, 1.149533, 1.201076, 1.229134, 1.206644, 1.166258, 1.115234, 1.049025, 0.9900099 };
   Double_t g_sub1_basic_div_fex1058[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sub1_basic_div_fey1058[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_sub1_basic_div_fx1058,g_sub1_basic_div_fy1058,g_sub1_basic_div_fex1058,g_sub1_basic_div_fey1058);
   gre->SetName("g_sub1_basic_div");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(22);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_sub1_basic_div1058 = new TH1F("Graph_g_sub1_basic_div1058","Graph",100,0,82.25);
   Graph_g_sub1_basic_div1058->SetMinimum(0.9660975);
   Graph_g_sub1_basic_div1058->SetMaximum(1.253046);
   Graph_g_sub1_basic_div1058->SetDirectory(nullptr);
   Graph_g_sub1_basic_div1058->SetStats(0);
   Graph_g_sub1_basic_div1058->SetLineWidth(2);
   Graph_g_sub1_basic_div1058->SetMarkerStyle(20);
   Graph_g_sub1_basic_div1058->SetMarkerSize(1.2);
   Graph_g_sub1_basic_div1058->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_sub1_basic_div1058->GetXaxis()->SetLabelFont(42);
   Graph_g_sub1_basic_div1058->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic_div1058->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic_div1058->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic_div1058->GetXaxis()->SetTitleFont(42);
   Graph_g_sub1_basic_div1058->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_sub1_basic_div1058->GetYaxis()->SetLabelFont(42);
   Graph_g_sub1_basic_div1058->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic_div1058->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic_div1058->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_basic_div1058->GetYaxis()->SetTitleFont(42);
   Graph_g_sub1_basic_div1058->GetZaxis()->SetLabelFont(42);
   Graph_g_sub1_basic_div1058->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sub1_basic_div1058->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sub1_basic_div1058->GetZaxis()->SetTitleOffset(1);
   Graph_g_sub1_basic_div1058->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sub1_basic_div1058);
   
   gre->Draw("pe");
   
   Double_t g_sub1_rand_div_fx1059[9] = { 2.5, 7.5, 15, 25, 35, 45, 55, 65, 75 };
   Double_t g_sub1_rand_div_fy1059[9] = { 0.9592734, 0.9625206, 0.980693, 0.9900623, 1.000023, 0.9972578, 0.9866018, 0.9614101, 0.93113 };
   Double_t g_sub1_rand_div_fex1059[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sub1_rand_div_fey1059[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   gre = new TGraphErrors(9,g_sub1_rand_div_fx1059,g_sub1_rand_div_fy1059,g_sub1_rand_div_fex1059,g_sub1_rand_div_fey1059);
   gre->SetName("g_sub1_rand_div");
   gre->SetTitle("Graph");

   ci = TColor::GetColor("#009900");
   gre->SetLineColor(ci);
   gre->SetLineWidth(2);

   ci = TColor::GetColor("#009900");
   gre->SetMarkerColor(ci);
   gre->SetMarkerStyle(26);
   gre->SetMarkerSize(1.7);
   
   TH1F *Graph_g_sub1_rand_div1059 = new TH1F("Graph_g_sub1_rand_div1059","Graph",100,0,82.25);
   Graph_g_sub1_rand_div1059->SetMinimum(0.9242407);
   Graph_g_sub1_rand_div1059->SetMaximum(1.006912);
   Graph_g_sub1_rand_div1059->SetDirectory(nullptr);
   Graph_g_sub1_rand_div1059->SetStats(0);
   Graph_g_sub1_rand_div1059->SetLineWidth(2);
   Graph_g_sub1_rand_div1059->SetMarkerStyle(20);
   Graph_g_sub1_rand_div1059->SetMarkerSize(1.2);
   Graph_g_sub1_rand_div1059->GetXaxis()->SetTitle("Centrality [%]");
   Graph_g_sub1_rand_div1059->GetXaxis()->SetLabelFont(42);
   Graph_g_sub1_rand_div1059->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sub1_rand_div1059->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sub1_rand_div1059->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_rand_div1059->GetXaxis()->SetTitleFont(42);
   Graph_g_sub1_rand_div1059->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
   Graph_g_sub1_rand_div1059->GetYaxis()->SetLabelFont(42);
   Graph_g_sub1_rand_div1059->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sub1_rand_div1059->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sub1_rand_div1059->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sub1_rand_div1059->GetYaxis()->SetTitleFont(42);
   Graph_g_sub1_rand_div1059->GetZaxis()->SetLabelFont(42);
   Graph_g_sub1_rand_div1059->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sub1_rand_div1059->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sub1_rand_div1059->GetZaxis()->SetTitleOffset(1);
   Graph_g_sub1_rand_div1059->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sub1_rand_div1059);
   
   gre->Draw("pe");
   
   TLegend *leg = new TLegend(0.18,0.18,0.3,0.3,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetTextSize(0.035);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   TLegendEntry *entry=leg->AddEntry("g_area_basic_div"," ","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(20);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_area_rand_div"," Area Method","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#ff0000");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(24);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_mult_basic_div"," ","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_mult_rand_div"," Multiplicity Method","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#3366ff");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(25);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_sub1_basic_div"," ","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(22);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_sub1_rand_div"," Iterative Method","P");
   entry->SetLineColor(1);
   entry->SetLineStyle(1);
   entry->SetLineWidth(1);

   ci = TColor::GetColor("#009900");
   entry->SetMarkerColor(ci);
   entry->SetMarkerStyle(26);
   entry->SetMarkerSize(1.7);
   entry->SetTextFont(42);
   leg->Draw();
   
   leg = new TLegend(0.5,0.18,0.7,0.3,NULL,"brNDC");
   leg->SetBorderSize(0);
   leg->SetTextSize(0.035);
   leg->SetLineColor(1);
   leg->SetLineStyle(1);
   leg->SetLineWidth(1);
   leg->SetFillColor(0);
   leg->SetFillStyle(0);
   entry=leg->AddEntry("g_poission_v2_over_basic","#sigma_{P}#kern[0.05]{#oplus}#kern[0.05]{#sigma_{NS}(v_{2})}/#sigma_{P}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(2);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   entry=leg->AddEntry("g_poission_v3_over_basic","#sigma_{P}#kern[0.05]{#oplus}#kern[0.05]{#sigma_{NS}(v_{2} + v_{3})}/#sigma_{P}","l");
   entry->SetLineColor(1);
   entry->SetLineStyle(10);
   entry->SetLineWidth(3);
   entry->SetMarkerColor(1);
   entry->SetMarkerStyle(21);
   entry->SetMarkerSize(1);
   entry->SetTextFont(42);
   leg->Draw();
   TLatex *   tex = new TLatex(0.45,0.88,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.82,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.72,"#it{Open Points: Randomized#kern[0.05]{#eta#phi}}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetTextSize(0.035);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.76,"#it{Closed Points: Basic Cones}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetTextSize(0.035);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
