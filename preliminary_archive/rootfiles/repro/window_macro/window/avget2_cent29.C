#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent29()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-12792.88,225.6143,72499.66);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent29_fx1150[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent29_fy1150[8] = { 63.72263, 360.5667, 3381.021, 13470.34, 33501.1, 62031.85, 93620.01, 54279.94 };
   Double_t g_avg_et2_cent29_fex1150[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent29_fey1150[8] = { 0.1149071, 0.8237176, 9.629724, 44.4013, 118.7727, 229.8752, 355.892, 210.023 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent29_fx1150,g_avg_et2_cent29_fy1150,g_avg_et2_cent29_fex1150,g_avg_et2_cent29_fey1150);
   gre->SetName("g_avg_et2_cent29");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent291150 = new TH1F("Graph_g_avg_et2_cent291150","Graph",100,0,185.8);
   Graph_g_avg_et2_cent291150->SetMinimum(1);
   Graph_g_avg_et2_cent291150->SetMaximum(68235.03);
   Graph_g_avg_et2_cent291150->SetDirectory(nullptr);
   Graph_g_avg_et2_cent291150->SetStats(0);
   Graph_g_avg_et2_cent291150->SetLineWidth(2);
   Graph_g_avg_et2_cent291150->SetMarkerStyle(20);
   Graph_g_avg_et2_cent291150->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent291150->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent291150->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent291150->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent291150->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent291150->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent291150->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent291150->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent291150->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent291150->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent291150->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent291150->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent291150->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent291150->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent291150->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent291150->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent291150->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent291150->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent291150->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent291150->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent291150);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"58-60%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
