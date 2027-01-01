#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent30()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-2.425448,227.8704,13.74421);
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
   
   Double_t g_avg_et_cent30_fx1071[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent30_fy1071[8] = { 0.06127012, 0.2416444, 0.7184666, 1.78296, 3.307362, 5.296903, 7.767771, 9.950557 };
   Double_t g_avg_et_cent30_fex1071[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent30_fey1071[8] = { 0.0001199139, 0.0004768452, 0.001435477, 0.003612848, 0.006798606, 0.01104448, 0.01627935, 0.02099809 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent30_fx1071,g_avg_et_cent30_fy1071,g_avg_et_cent30_fex1071,g_avg_et_cent30_fey1071);
   gre->SetName("g_avg_et_cent30");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent301071 = new TH1F("Graph_g_avg_et_cent301071","Graph",100,0,185.8);
   Graph_g_avg_et_cent301071->SetMinimum(0);
   Graph_g_avg_et_cent301071->SetMaximum(12.93572);
   Graph_g_avg_et_cent301071->SetDirectory(nullptr);
   Graph_g_avg_et_cent301071->SetStats(0);
   Graph_g_avg_et_cent301071->SetLineWidth(2);
   Graph_g_avg_et_cent301071->SetMarkerStyle(20);
   Graph_g_avg_et_cent301071->SetMarkerSize(1.2);
   Graph_g_avg_et_cent301071->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent301071->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent301071->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent301071->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent301071->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent301071->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent301071->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent301071->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent301071->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent301071->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent301071->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent301071->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent301071->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent301071->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent301071->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent301071->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent301071->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent301071->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent301071->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent301071->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent301071);
   
   gre->Draw("ap");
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
      tex = new TLatex(0.19,0.75,"60-62%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
