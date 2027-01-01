#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent23()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-5.538192,227.8704,31.38309);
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
   
   Double_t g_avg_et_cent23_fx1064[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent23_fy1064[8] = { 0.1393092, 0.55001, 1.636956, 4.063298, 7.549424, 12.09372, 17.73386, 22.72079 };
   Double_t g_avg_et_cent23_fex1064[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent23_fey1064[8] = { 0.0001918783, 0.0007635747, 0.002295207, 0.005763697, 0.01082739, 0.01753307, 0.02588275, 0.03343402 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent23_fx1064,g_avg_et_cent23_fy1064,g_avg_et_cent23_fex1064,g_avg_et_cent23_fey1064);
   gre->SetName("g_avg_et_cent23");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent231064 = new TH1F("Graph_g_avg_et_cent231064","Graph",100,0,185.8);
   Graph_g_avg_et_cent231064->SetMinimum(0);
   Graph_g_avg_et_cent231064->SetMaximum(29.53702);
   Graph_g_avg_et_cent231064->SetDirectory(nullptr);
   Graph_g_avg_et_cent231064->SetStats(0);
   Graph_g_avg_et_cent231064->SetLineWidth(2);
   Graph_g_avg_et_cent231064->SetMarkerStyle(20);
   Graph_g_avg_et_cent231064->SetMarkerSize(1.2);
   Graph_g_avg_et_cent231064->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent231064->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent231064->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent231064->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent231064->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent231064->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent231064->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent231064->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent231064->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent231064->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent231064->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent231064->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent231064->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent231064->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent231064->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent231064->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent231064->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent231064->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent231064->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent231064->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent231064);
   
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
      tex = new TLatex(0.19,0.75,"46-48%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
